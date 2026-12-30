"""Статистики одного локуса. Здесь c имеет оси SNP × группа × генотип 0, 1, 2."""

import hashlib
import numpy as np
from scipy.special import rel_entr, xlogy

DIST = (
    "bhattacharyya",
    "hellinger",
    "tv",
    "kl_maxdir",
    "jeffreys",
    "js",
    "chernoff",
    "renyi2_maxdir",
)
REPS = ("allele", "hwe", "emp")
DIST_NAMES = tuple(
    f"{d}_{r}" for r in REPS for d in (DIST + (("wasserstein",) if r != "allele" else ()))
)


def divide(num, den):
    """Undefined ratio is NaN, never silently zero."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(den != 0, np.asarray(num) / den, np.nan)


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
    nc = divide(total - divide((n * n).sum(axis=1), total), k - 1)
    ac = cts[:, :, 1] + 2 * cts[:, :, 2]
    p = divide(ac, 2 * n)
    pb = divide(ac.sum(axis=1), 2 * total)
    ss = divide((n * (p - pb[:, None]) ** 2).sum(axis=1), nbar * (k - 1))
    hb = divide(cts[:, :, 1].sum(axis=1), total)
    common = pb * (1 - pb) - (k - 1) * ss / k
    a = divide(nbar, nc) * (ss - divide(common - hb / 4, nbar - 1))
    b = divide(nbar, nbar - 1) * (common - divide((2 * nbar - 1) * hb, 4 * nbar))
    c = hb / 2
    den = a + b + c
    result = divide(a, den)
    return np.where((nbar > 1) & (nc > 0) & (den > 0), result, np.nan)


def hudson_components(p, an, a, b):
    """Bhatia/Hudson finite-sample corrected two-population estimator."""
    x, y = p[:, a], p[:, b]
    den = x * (1 - y) + y * (1 - x)
    num = (x - y) ** 2 - divide(x * (1 - x), an[:, a] - 1) - divide(y * (1 - y), an[:, b] - 1)
    return num, den


def probabilities(counts, alpha):
    """ALT allele distribution, HWE genotype model, empirical genotype model."""
    c = np.asarray(counts, dtype=np.float64)
    n = c.sum(axis=-1)
    p = (c[..., 1] + 2 * c[..., 2] + alpha) / (2 * n + 2 * alpha)
    allele = np.stack((1 - p, p), axis=-1)
    hwe = np.stack(((1 - p) ** 2, 2 * p * (1 - p), p * p), axis=-1)
    emp = (c + alpha) / (n[..., None] + 3 * alpha)
    return allele, hwe, emp


def pair_distances(p, q, genotype, iterations=24):
    """Broadcastable probability arrays, common support Chernoff optimization."""
    # Clip roundoff only, not probabilities. Raw alpha=0 is allowed.
    bc = np.clip(np.sqrt(p * q).sum(axis=-1), 0, 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        bh = -np.log(bc)
    hel = np.sqrt(np.maximum(0, 1 - bc))
    tv = np.abs(p - q).sum(axis=-1) * 0.5
    kl1 = rel_entr(p, q).sum(axis=-1)
    kl2 = rel_entr(q, p).sum(axis=-1)
    mid = (p + q) * 0.5
    js = 0.5 * (rel_entr(p, mid).sum(axis=-1) + rel_entr(q, mid).sum(axis=-1))
    # Renyi divergence order 2; 0/0 contributes zero, positive/0 = inf.
    with np.errstate(divide="ignore", invalid="ignore"):
        ren1 = np.log(np.where(p == 0, 0, p * p / q).sum(axis=-1))
        ren2 = np.log(np.where(q == 0, 0, q * q / p).sum(axis=-1))
    # C(s) = sum p^s q^(1-s), minimized on [0,1]; derivative monotone.
    # For zero support use one-sided limits at endpoints.
    shared = (p > 0) & (q > 0)
    with np.errstate(divide="ignore"):
        lp = np.log(np.where(shared, p, 1))
        lq = np.log(np.where(shared, q, 1))
    lr = lp - lq
    lo = np.zeros(bc.shape)
    hi = np.ones(bc.shape)
    for _ in range(iterations):
        s = (lo + hi) * 0.5
        term = np.where(shared, np.exp(lq + s[..., None] * lr), 0)
        der = (term * lr).sum(axis=-1)
        lo = np.where(der < 0, s, lo)
        hi = np.where(der >= 0, s, hi)
    s = (lo + hi) * 0.5
    coeff = np.where(shared, np.exp(lq + s[..., None] * lr), 0).sum(axis=-1)
    coeff = np.minimum(
        coeff, np.minimum(np.where(shared, p, 0).sum(axis=-1), np.where(shared, q, 0).sum(axis=-1))
    )
    with np.errstate(divide="ignore"):
        ch = -np.log(np.clip(coeff, 0, 1))
    vals = (bh, hel, tv, np.maximum(kl1, kl2), kl1 + kl2, js, ch, np.maximum(ren1, ren2))
    if genotype:
        vals += (np.abs(np.cumsum(p - q, axis=-1)[..., :-1]).sum(axis=-1),)
    return np.stack([np.maximum(v, 0) for v in vals], axis=-1)


def pair_summary(values):
    """Aggregate only defined pairwise FSTs; undefined individual pairs remain NaN."""
    valid = ~np.isnan(values)
    count = valid.sum(axis=1)
    mean = divide(np.where(valid, values, 0).sum(axis=1), count)
    low = np.where(count > 0, np.where(valid, values, np.inf).min(axis=1), np.nan)
    high = np.where(count > 0, np.where(valid, values, -np.inf).max(axis=1), np.nan)
    return mean, low, high


def random_scores(rows, seed):
    # Separate stream offset for each seed. v2 used consecutive row offsets.
    key = int.from_bytes(
        hashlib.blake2b(f"random-order:{seed}".encode(), digest_size=8).digest(), "little"
    )
    return (hash64(rows, key) >> 11).astype(float) / 2**53
