#!/usr/bin/env python3
"""Stream population AC/AN for S2, using only training animals of the selected split."""
import argparse
import json
from pathlib import Path
import h5py
import numpy as np
import pandas as pd

BLOCK = 8192


def iter_population_counts(cache, split='full', block=BLOCK):
    """Yield (row_index, AC, AN) for S2 loci; columns ordered by sorted population name.

    AC = ALT copies, AN = called allele copies. AF = AC/AN (undefined at AN=0).
    Coordinates and GT remain in genotypes.h5, addressed by row_index.
    """
    samples = pd.read_csv(cache / 'samples.tsv', sep='\t', dtype={'sample_id':str})
    splits = pd.read_csv(cache / 'splits.tsv', sep='\t')
    match = splits.loc[splits.split == split]
    if len(match) != 1:
        raise ValueError(f'Unknown or ambiguous split: {split}')
    k = int(match.mask_index.iloc[0])
    with h5py.File(cache / 'genotypes.h5', 'r') as h:
        if list(samples.sample_id) != h['sample_ids'].asstr()[:].tolist():
            raise ValueError('Sample order mismatch')
        training = h['train_membership'][:, k].astype(bool)
        pops = samples.population.to_numpy()
        groups = [np.flatnonzero(training & (pops == p)) for p in sorted(set(pops))]
        if any(len(ids) == 0 for ids in groups):
            raise ValueError('Empty training population')
        nsites = h['gt'].shape[0]
        for start in range(0, nsites, block):
            end = min(start+block, nsites)
            keep = ((h['s2_mask'][start:end,k//8] >> (k%8)) & 1).astype(bool)
            if not keep.any():
                continue
            g = h['gt'][start:end][keep]
            row = (start + np.flatnonzero(keep)).astype(np.uint32)
            ac = np.stack([np.maximum(g[:,ids],0).sum(axis=1) for ids in groups],axis=1).astype(np.uint16)
            an = np.stack([2*(g[:,ids]>=0).sum(axis=1) for ids in groups],axis=1).astype(np.uint16)
            if np.any(an == 0) or np.any(ac > an):
                raise ValueError('Invalid allele counts at S2 locus')
            yield row, ac, an


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--species',choices=['polar_bear','beluga'],required=True)
    p.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[1])
    p.add_argument('--split',default='full')
    p.add_argument('--smoke',action='store_true')
    p.add_argument('--summary-only',action='store_true',help='No per-locus output file')
    args = p.parse_args()
    root = args.root.resolve() / 'results' / args.species
    cache = root / '02_genotypes' / ('s2_smoke' if args.smoke else 's2')
    if (cache / 'DONE').read_text().strip() != ('SMOKE' if args.smoke else 'FULL'):
        raise ValueError('S2 cache incomplete')
    samples = pd.read_csv(cache/'samples.tsv',sep='\t',dtype={'sample_id':str})
    splits = pd.read_csv(cache/'splits.tsv',sep='\t')
    match = splits.loc[splits.split == args.split]
    if len(match) != 1:
        raise ValueError('Unknown split; see splits.tsv')
    expected = int(match.n_S2.iloc[0])
    names = sorted(samples.population.unique())
    n = len(names)
    out = root / '04_statistics' / ('s2_smoke' if args.smoke else 's2') / args.split
    tmp = out.with_name(out.name+'.partial')
    if out.exists() or tmp.exists():
        raise FileExistsError(f'Inspect existing result {out} or {tmp}')
    tmp.mkdir(parents=True)
    count = 0
    mono_ref = np.zeros(n,dtype=np.int64); mono_alt = mono_ref.copy()
    ac_sum = mono_ref.copy(); an_sum = mono_ref.copy()
    sum_af = np.zeros(n); sum_he = np.zeros(n)
    h = None
    try:
        if not args.summary_only:
            h = h5py.File(tmp/'allele_counts.h5','w')
            h.attrs['split'] = args.split
            h.attrs['source_cache'] = str(cache)
            h.attrs['AF_definition'] = 'AC/AN; ALT allele'
            h.create_dataset('population',data=np.asarray(names,dtype='S'))
            h.create_dataset('row_index',shape=(expected,),maxshape=(None,),chunks=(BLOCK,),dtype='u4',compression='lzf')
            for field in ['AC','AN']:
                h.create_dataset(field,shape=(expected,n),maxshape=(None,n),chunks=(BLOCK,n),dtype='u2',compression='lzf')
        for row,ac,an in iter_population_counts(cache,args.split):
            end=count+len(row)
            if end>expected:
                raise ValueError('More sites than S2 manifest')
            if h is not None:
                h['row_index'][count:end]=row
                h['AC'][count:end]=ac
                h['AN'][count:end]=an
            af=ac/an
            mono_ref+=(ac==0).sum(axis=0)
            mono_alt+=(ac==an).sum(axis=0)
            ac_sum+=ac.sum(axis=0,dtype=np.int64)
            an_sum+=an.sum(axis=0,dtype=np.int64)
            sum_af+=af.sum(axis=0)
            sum_he+=(2*af*(1-af)).sum(axis=0)
            count=end
        if count!=expected:
            raise ValueError(f'Site count {count} != {expected}')
    finally:
        if h is not None:
            h.close()
    summary=pd.DataFrame({'population':names,'n_train':[int(match['n_train_'+p].iloc[0]) for p in names],
                          'n_S2':count,'fixed_REF':mono_ref,'fixed_ALT':mono_alt,
                          'polymorphic':count-mono_ref-mono_alt,'AC_sum':ac_sum,'AN_sum':an_sum,
                          'mean_AF':sum_af/count if count else np.nan,
                          'mean_2p1mp':sum_he/count if count else np.nan})
    summary.to_csv(tmp/'population_summary.tsv',sep='\t',index=False)
    (tmp/'DONE').write_text('SMOKE\n' if args.smoke else 'FULL\n')
    tmp.rename(out)
    print(summary.to_string(index=False),flush=True)
    print('DONE:',out,flush=True)

if __name__=='__main__':
    main()
