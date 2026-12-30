#!/usr/bin/env python3
"""Stage 11–13: independent SNP scores in one existing training-only S2 split."""
import argparse
import csv
import hashlib
import itertools
import json
import math
import os
import shutil
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
from scipy.special import xlogy, rel_entr

VERSION = "1.0"
SPECIES = ("polar_bear", "beluga")
DIST = ("bhattacharyya", "hellinger", "tv", "kl_maxdir", "jeffreys",
        "js", "chernoff", "renyi2_maxdir")
REPS = ("allele", "hwe", "emp")
DIST_NAMES = tuple(f"{d}_{r}" for r in REPS for d in
                   (DIST + (("wasserstein",) if r != "allele" else ())))
SENTINEL = np.iinfo(np.uint32).max


def divide(num, den):
    """Undefined ratio is NaN, never silently zero."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(den != 0, np.asarray(num) / den, np.nan)


def positive_ratio(num, den):
    """For nonnegative between/within scores: +inf if positive/0."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.asarray(num) / den


def entropy(p, axis=-1):
    return -xlogy(p, p).sum(axis=axis)


def hash64(x, seed):
    """Deterministic SplitMix64 permutation of uint64 row indices."""
    x = np.asarray(x, dtype=np.uint64)
    with np.errstate(over="ignore"):
        z = x + np.uint64(seed) + np.uint64(0x9E3779B97F4A7C15)
        z = (z ^ (z >> 30)) * np.uint64(0xBF58476D1CE4E5B9)
        z = (z ^ (z >> 27)) * np.uint64(0x94D049BB133111EB)
        return z ^ (z >> 31)


def split_seed(seed, species, split, label):
    data = f"{seed}|{species}|{split}|{label}".encode()
    return int.from_bytes(hashlib.blake2b(data, digest_size=8).digest(), "little")


def wc_fst(counts):
    """Weir–Cockerham 1984 theta for one biallelic SNP per row.
    Biallelic components for REF/ALT are identical, so compute ALT only.
    counts: variants x populations x (n0,n1,n2).
    """
    cts = counts.astype(np.float64, copy=False)
    n = cts.sum(axis=2)
    k = n.shape[1]
    total = n.sum(axis=1)
    nbar = total / k
    nc = divide(total - divide((n*n).sum(axis=1), total), k-1)
    ac = cts[:, :, 1] + 2*cts[:, :, 2]
    p = divide(ac, 2*n)
    pb = divide(ac.sum(axis=1), 2*total)
    ss = divide((n*(p-pb[:, None])**2).sum(axis=1), nbar*(k-1))
    hb = divide(cts[:, :, 1].sum(axis=1), total)
    common = pb*(1-pb) - (k-1)*ss/k
    a = divide(nbar,nc)*(ss-divide(common-hb/4,nbar-1))
    b = divide(nbar,nbar-1)*(common-divide((2*nbar-1)*hb,4*nbar))
    c = hb/2
    den = a+b+c
    result = divide(a, den)
    return np.where((nbar > 1) & (nc > 0) & (den > 0), result, np.nan)


def hudson_components(p, an, a, b):
    """Bhatia/Hudson finite-sample corrected two-population estimator."""
    x,y = p[:,a],p[:,b]
    den = x*(1-y)+y*(1-x)
    num = (x-y)**2 - divide(x*(1-x),an[:,a]-1) - divide(y*(1-y),an[:,b]-1)
    return num, den


def probabilities(counts, alpha):
    """ALT allele distribution, HWE genotype model, empirical genotype model."""
    c = np.asarray(counts, dtype=np.float64)
    n = c.sum(axis=-1)
    p = (c[...,1]+2*c[...,2]+alpha)/(2*n+2*alpha)
    allele = np.stack((1-p,p), axis=-1)
    hwe = np.stack(((1-p)**2,2*p*(1-p),p*p),axis=-1)
    emp = (c+alpha)/(n[...,None]+3*alpha)
    return allele,hwe,emp


def pair_distances(p, q, genotype, iterations=24):
    """Broadcastable probability arrays, common support Chernoff optimization."""
    # Clip roundoff only, not probabilities. Raw alpha=0 is allowed.
    bc = np.clip(np.sqrt(p*q).sum(axis=-1),0,1)
    with np.errstate(divide="ignore", invalid="ignore"):
        bh = -np.log(bc)
    hel = np.sqrt(np.maximum(0,1-bc))
    tv = np.abs(p-q).sum(axis=-1)*0.5
    kl1 = rel_entr(p,q).sum(axis=-1)
    kl2 = rel_entr(q,p).sum(axis=-1)
    mid = (p+q)*0.5
    js = 0.5*(rel_entr(p,mid).sum(axis=-1)+rel_entr(q,mid).sum(axis=-1))
    # Renyi divergence order 2; 0/0 contributes zero, positive/0 = inf.
    with np.errstate(divide="ignore",invalid="ignore"):
        ren1 = np.log(np.where(p==0,0,p*p/q).sum(axis=-1))
        ren2 = np.log(np.where(q==0,0,q*q/p).sum(axis=-1))
    # C(s) = sum p^s q^(1-s), minimized on [0,1]; derivative monotone.
    # For zero support use one-sided limits at endpoints.
    shared = (p>0)&(q>0)
    with np.errstate(divide="ignore"):
        lp = np.log(np.where(shared,p,1))
        lq = np.log(np.where(shared,q,1))
    lr = lp-lq
    lo = np.zeros(bc.shape)
    hi = np.ones(bc.shape)
    for _ in range(iterations):
        s = (lo+hi)*0.5
        term = np.where(shared,np.exp(lq+s[...,None]*lr),0)
        der = (term*lr).sum(axis=-1)
        lo = np.where(der<0,s,lo)
        hi = np.where(der>=0,s,hi)
    s = (lo+hi)*0.5
    coeff = np.where(shared,np.exp(lq+s[...,None]*lr),0).sum(axis=-1)
    coeff = np.minimum(coeff,np.minimum(np.where(shared,p,0).sum(axis=-1),
                                        np.where(shared,q,0).sum(axis=-1)))
    with np.errstate(divide="ignore"):
        ch = -np.log(np.clip(coeff,0,1))
    vals = (bh,hel,tv,np.maximum(kl1,kl2),kl1+kl2,js,ch,np.maximum(ren1,ren2))
    if genotype:
        vals += (np.abs(np.cumsum(p-q,axis=-1)[...,:-1]).sum(axis=-1),)
    return np.stack([np.maximum(v,0) for v in vals], axis=-1)


class StateTable:
    """Each small population has only finitely many possible genotype count triples."""
    def __init__(self, n, min_called, alpha):
        self.base = n+1
        self.lookup = np.full(self.base**3,-1,dtype=np.int32)
        states = np.array([(a,b,t-a-b) for t in range(max(1,min_called),n+1)
                           for a in range(t+1) for b in range(t-a+1)],dtype=np.int32)
        self.lookup[self.encode(states)] = np.arange(len(states),dtype=np.int32)
        self.probs = probabilities(states,alpha)
        self.nstates = len(states)

    def encode(self, c):
        c = c.astype(np.int32,copy=False)
        return (c[...,0]*self.base+c[...,1])*self.base+c[...,2]

    def index(self, c):
        key = self.encode(c)
        if np.any(key<0) or np.any(key>=len(self.lookup)):
            raise ValueError("Genotype count outside state table")
        idx = self.lookup[key]
        if np.any(idx<0):
            raise ValueError("S2 population call-rate violation; inspect cache policy")
        return idx


class DistanceLookup:
    """Precompute expensive distances once per pair of possible count states.
    Across millions of variants, retrieve them using integer indexing.
    """
    def __init__(self, sizes, cr, alpha, lookup_mib=2048):
        self.states = [StateTable(int(n),int(math.ceil(n*cr/100-1e-10)),alpha) for n in sizes]
        self.pairs = list(itertools.combinations(range(len(sizes)),2))
        nbytes = sum(self.states[a].nstates*self.states[b].nstates*len(DIST_NAMES)*8
                     for a,b in self.pairs)
        if nbytes > lookup_mib*1024**2:
            raise MemoryError(f"Distance lookup requires {nbytes/1024**2:.0f} MiB; "
                              "raise --lookup-mib or reduce population state-space")
        print(f"Distance lookup: {nbytes/1024**2:.1f} MiB; "
              f"states={[s.nstates for s in self.states]}",flush=True)
        self.tables = []
        for a,b in self.pairs:
            A,B = self.states[a],self.states[b]
            table = np.empty((A.nstates,B.nstates,len(DIST_NAMES)),dtype=np.float64)
            # Bound intermediate arrays even when many states exist.
            step = max(1,min(128,32768//B.nstates))
            for start in range(0,A.nstates,step):
                end=min(start+step,A.nstates)
                off=0
                for r in range(3):
                    d=pair_distances(A.probs[r][start:end,None,:],
                                     B.probs[r][None,:,:],r!=0)
                    table[start:end,:,off:off+d.shape[-1]]=d
                    off+=d.shape[-1]
            self.tables.append(table)

    def summarize(self, counts):
        ids=[t.index(counts[:,i,:]) for i,t in enumerate(self.states)]
        n=len(counts)
        total=np.zeros((n,len(DIST_NAMES)),dtype=np.float64)
        low=np.full((n,len(DIST_NAMES)),np.inf,dtype=np.float64)
        high=np.full((n,len(DIST_NAMES)),-np.inf,dtype=np.float64)
        for (a,b),table in zip(self.pairs,self.tables):
            score=table[ids[a],ids[b]]
            total+=score
            np.minimum(low,score,out=low)
            np.maximum(high,score,out=high)
        return total/len(self.pairs),low,high


def pair_summary(values):
    """Aggregate only defined pairwise FSTs; undefined individual pairs remain NaN."""
    valid=~np.isnan(values)
    count=valid.sum(axis=1)
    mean=divide(np.where(valid,values,0).sum(axis=1),count)
    low=np.where(count>0,np.where(valid,values,np.inf).min(axis=1),np.nan)
    high=np.where(count>0,np.where(valid,values,-np.inf).max(axis=1),np.nan)
    return mean,low,high


