#!/usr/bin/env python3
"""One structural genotype cache, S2 full-cohort catalog, training-only S2 masks."""
import argparse
import csv
import gzip
import json
import shutil
from itertools import groupby
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

BASES = set('ACGT')
BLOCK = 8192
POLICY = {'global_CR_pct': 95, 'population_CR_pct': 90, 'MAC': 1,
          'GT': 'raw', 'unique_coordinates': True, 'autosomes_only': True,
          'canonical_biallelic_SNP': True}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def extract_gt(v, n):
    # Same diploid GT interpretation as 03_variant_qc.py.
    raw = np.asarray(v.genotype.array())
    if raw.shape == (n, 3):
        a = raw[:, :2].astype(np.int32, copy=True)
    else:
        a = np.full((n, 2), -1, dtype=np.int32)
        for i, g in enumerate(v.genotypes):
            if len(g) == 3:
                a[i] = g[:2]
    valid = ((a >= 0) & (a < 2)).all(axis=1)
    return np.where(valid, a.sum(axis=1), -1).astype(np.int8)


def load_splits(root, species, samples, config):
    """Return split manifest and boolean sample x split membership."""
    cv = pd.read_csv(root / 'results' / species / '03_cv_splits/cv_splits.tsv',
                     sep='\t', dtype={'sample_id': str, 'relatedness_group': str})
    n = len(samples)
    ids = samples.sample_id.to_numpy()
    pops = samples.population.to_numpy()
    groups = samples.relatedness_group.to_numpy()
    expected_classes = set(pops)
    lookup = {s: i for i, s in enumerate(ids)}
    require(set(cv.sample_id) <= set(ids), 'Unknown CV sample')
    cv_indices = cv.sample_id.map(lookup).to_numpy()
    require(np.array_equal(cv_indices, cv.matrix_index.to_numpy()), 'CV matrix index mismatch')
    require(np.array_equal(pops[cv_indices], cv.population.to_numpy()), 'CV population mismatch')
    require(np.array_equal(groups[cv_indices], cv.relatedness_group.to_numpy()), 'CV group mismatch')
    records = [{'mask_index': 0, 'split': 'full', 'repeat': 0, 'outer_fold': 0, 'inner_fold': 0,
                'n_train': n}]
    membership = [np.ones(n, dtype=bool)]
    validation = config['validation']
    def indices(frame, role):
        a = frame.loc[frame.role == role, 'matrix_index'].to_numpy(dtype=int)
        require(len(a) == len(set(a)), f'Duplicate {role} samples')
        return a
    def check(train, test, parent):
        require(not set(train) & set(test), 'Sample leakage')
        require(set(train) | set(test) == set(parent), 'Partition mismatch')
        require(not set(groups[train]) & set(groups[test]), 'Relatedness leakage')
        require(set(pops[train]) == expected_classes and set(pops[test]) == expected_classes,
                'Missing class in split')
    def append(a, r, o, i):
        mask = np.zeros(n, dtype=bool)
        mask[a] = True
        k = len(membership)
        records.append({'mask_index': k, 'split': f'r{r:02d}_o{o:02d}_i{i:02d}',
                        'repeat': r, 'outer_fold': o, 'inner_fold': i, 'n_train': len(a)})
        membership.append(mask)
    for r in range(1, validation['repeats'] + 1):
        tests = []
        for o in range(1, validation['outer_folds'] + 1):
            frame = cv[(cv.repeat == r) & (cv.outer_fold == o)]
            outer = frame[frame.inner_fold == 0]
            train, test = indices(outer, 'outer_train'), indices(outer, 'outer_test')
            check(train, test, range(n))
            tests.extend(test)
            append(train, r, o, 0)
            vals = []
            for i in range(1, validation['inner_folds'] + 1):
                inner = frame[frame.inner_fold == i]
                it, iv = indices(inner, 'inner_train'), indices(inner, 'inner_validation')
                check(it, iv, train)
                vals.extend(iv)
                append(it, r, o, i)
            require(sorted(vals) == sorted(train), 'Inner validation not a partition')
        require(sorted(tests) == list(range(n)), 'Outer tests not a partition')
    expected_rows = sum(x['n_train'] for x in records[1:] if x['inner_fold'] == 0)
    # All outer roles sum to n per fold; inner roles sum to outer training size per inner fold.
    require(len(cv) == n * validation['repeats'] * validation['outer_folds'] +
            expected_rows * validation['inner_folds'], 'Unexpected CV rows')
    return pd.DataFrame(records), np.stack(membership, axis=1)


class S2:
    def __init__(self, populations, membership):
        self.n = membership.sum(axis=0).astype(np.int32)
        self.groups = []
        for p in sorted(set(populations)):
            ids = np.flatnonzero(populations == p)
            w = membership[ids].astype(np.float32)
            size = w.sum(axis=0).astype(np.int32)
            require(np.all(size > 0), 'Empty training population')
            self.groups.append((p, ids, w, size))

    def calculate(self, g):
        # Counts are integers < 2*N. float32 GEMM sums them exactly at this N.
        # Each column uses only samples belonging to its training subset.
        calls = np.zeros((len(g), len(self.n)), dtype=np.int32)
        ac = np.zeros_like(calls)
        pop_ok = np.ones_like(calls, dtype=bool)
        min_cr = np.ones(len(g), dtype=np.float64)
        for _, ids, w, size in self.groups:
            sub = g[:, ids]
            c = ((sub >= 0).astype(np.float32) @ w).astype(np.int32)
            a = (np.maximum(sub, 0).astype(np.float32) @ w).astype(np.int32)
            calls += c
            ac += a
            pop_ok &= 100 * c >= POLICY['population_CR_pct'] * size
            min_cr = np.minimum(min_cr, c[:, 0] / size[0])
        mac = np.minimum(ac, 2*calls-ac)
        keep = (100*calls >= POLICY['global_CR_pct']*self.n) & pop_ok & (mac >= POLICY['MAC'])
        return keep, ac[:, 0], 2*calls[:, 0], mac[:, 0], min_cr


def build(args):
    from cyvcf2 import VCF
    root = args.root.resolve()
    config = json.loads((root / 'configs/project.json').read_text())
    cfg = config['species'][args.species]
    species_dir = root / 'results' / args.species
    qc = species_dir / '01_qc'
    samples = pd.read_csv(qc / 'reference_samples.tsv', sep='\t', dtype={'sample_id': str})
    samples = samples.sort_values('matrix_index').reset_index(drop=True)
    n = len(samples)
    require(n == cfg['n_reference_samples'], 'Unexpected sample count')
    require(samples.sample_id.is_unique and list(samples.matrix_index) == list(range(n)), 'Invalid sample order')
    require(samples.population.value_counts().to_dict() == cfg['populations'], 'Population count mismatch')
    manifest, membership = load_splits(root, args.species, samples, config)
    selector = S2(samples.population.to_numpy(), membership)
    for p, _, _, size in selector.groups:
        manifest['n_train_' + p] = size
    chroms = [x.split()[0] for x in (root / cfg['autosomes']).read_text().splitlines() if x.strip()]
    require(len(set(chroms)) == len(chroms) == cfg['n_autosomes'], 'Invalid autosome map')
    chrom_code = {c: i for i, c in enumerate(chroms)}
    expected_structural = expected_full = expected_records = None
    if args.max_records is None:
        audit = qc / 'audit'
        require((audit / 'DONE').read_text().strip() == 'FULL', 'Full QC audit required')
        vs = pd.read_csv(audit / 'variant_summary.tsv', sep='\t').set_index('metric')['count']
        expected_structural = int(vs['unique_biallelic_sites_audited'])
        expected_records = int((species_dir / '00_inventory/variant_count.txt').read_text())
        q = pd.read_csv(audit / 'qc_threshold_summary.tsv', sep='\t')
        q = q[(q.profile == 'raw') & (q.min_global_CR_pct == 95) &
              (q.min_population_CR_pct == 90) & (q.min_MAC == 1)]
        require(len(q) == 1, 'Expected exactly one S2 QC audit row')
        expected_full = int(q.n_sites.iloc[0])
    out = species_dir / '02_genotypes' / ('s2_smoke' if args.max_records else 's2')
    tmp = out.with_name(out.name + '.partial')
    require(not out.exists() and not tmp.exists(), f'Output exists: {out} or {tmp}; inspect before rerunning')
    out.parent.mkdir(parents=True, exist_ok=True)
    # Conservative uncompressed estimate incl. masks, coordinates and catalog headroom.
    est_n = expected_structural if expected_structural is not None else args.max_records + 10000
    min_free = est_n * (n + (len(manifest)+7)//8 + 8 + 30) + 512 * 1024**2
    require(shutil.disk_usage(out.parent).free > min_free, 'Insufficient free disk for conservative estimate')
    tmp.mkdir()
    samples.to_csv(tmp / 'samples.tsv', sep='\t', index=False)
    manifest.to_csv(tmp / 'splits.tsv', sep='\t', index=False)
    vcf = VCF(str(root / cfg['bcf']), samples=samples.sample_id.tolist(), strict_gt=True, threads=args.threads)
    require(list(vcf.samples) == list(samples.sample_id), 'BCF sample order mismatch')
    require(set(chroms) <= set(vcf.seqnames), 'Autosome absent from BCF header')
    counts = np.zeros(len(manifest), dtype=np.int64)
    seen = written = 0
    buffers = []
    last_chrom, last_pos, finished = None, 0, set()
    mask_width = (len(manifest)+7)//8
    shape = (0,) if expected_structural is None else (expected_structural,)
    with h5py.File(tmp / 'genotypes.h5', 'w') as h, gzip.open(tmp / 'S2_full.tsv.gz', 'wt', compresslevel=3) as cat:
        h.attrs['layout'] = 'variant_major'; h.attrs['missing_GT'] = -1
        h.attrs['policy'] = json.dumps(POLICY); h.attrs['mask_bitorder'] = 'little'
        h.attrs['n_splits'] = len(manifest); h.attrs['species'] = args.species
        h.create_dataset('chrom_names', data=np.asarray(chroms, dtype='S'))
        h.create_dataset('sample_ids', data=np.asarray(samples.sample_id.tolist(), dtype='S'))
        h.create_dataset('train_membership', data=membership.astype(np.uint8))
        def ds(name, dtype, width=None):
            tail = () if width is None else (width,)
            return h.create_dataset(name, shape=shape+tail, maxshape=(None,)+tail,
                                    chunks=(BLOCK,)+tail, dtype=dtype, compression='lzf')
        datasets = {'gt': ds('gt', 'i1', n), 'mask': ds('s2_mask', 'u1', mask_width),
                    'chrom': ds('chrom_code', 'u2'), 'pos': ds('pos', 'u4'),
                    'ref': ds('ref', 'S1'), 'alt': ds('alt', 'S1')}
        cat.write('row_index\tchrom\tpos\tref\talt\tAC\tAN\tMAC\tmin_population_CR\n')
        def flush():
            nonlocal written
            if not buffers:
                return
            c, p, r, a, g = zip(*buffers)
            g = np.stack(g)
            keep, ac, an, mac, mincr = selector.calculate(g)
            packed = np.packbits(keep, axis=1, bitorder='little')
            end = written + len(g)
            require(expected_structural is None or end <= expected_structural, 'More structural sites than audit')
            for name, value in [('gt',g),('mask',packed),('chrom',c),('pos',p),('ref',np.asarray(r,dtype='S1')),('alt',np.asarray(a,dtype='S1'))]:
                d = datasets[name]
                if d.shape[0] < end:
                    d.resize(end, axis=0)
                d[written:end] = value
            counts[:] += keep.sum(axis=0, dtype=np.int64)
            cat.writelines(f'{written+j}\t{chroms[c[j]]}\t{p[j]}\t{r[j]}\t{a[j]}\t{ac[j]}\t{an[j]}\t{mac[j]}\t{mincr[j]:.8f}\n'
                           for j in np.flatnonzero(keep[:,0]))
            written = end
            buffers.clear()
        for (chrom, pos), iterator in groupby(vcf, key=lambda v: (v.CHROM, v.POS)):
            if args.max_records is not None and seen >= args.max_records:
                break
            records = list(iterator)
            before = seen; seen += len(records)
            if chrom != last_chrom:
                require(chrom not in finished, f'Unsorted contig {chrom}')
                if last_chrom is not None:
                    finished.add(last_chrom)
                last_chrom, last_pos = chrom, 0
            require(pos >= last_pos, f'Unsorted {chrom}:{pos}')
            last_pos = pos
            if chrom in chrom_code and len(records) == 1:
                v = records[0]
                al = [v.REF] + [a for a in (v.ALT or []) if a not in (None, '.')]
                if len(al) == 2 and len(set(al)) == 2 and all(a in BASES for a in al):
                    buffers.append((chrom_code[chrom], pos, al[0], al[1], extract_gt(v, n)))
                    if len(buffers) >= BLOCK:
                        flush()
            if seen // 500000 != before // 500000:
                print(f'{args.species}: records={seen:,} structural_written={written:,} full_S2={counts[0]:,}', flush=True)
        flush()
        require(written > 0, 'No structural SNPs')
        if expected_structural is not None:
            require(seen == expected_records, f'Record count {seen} != {expected_records}')
            require(written == expected_structural, f'Structural count {written} != {expected_structural}')
            require(counts[0] == expected_full, f'S2 count {counts[0]} != {expected_full}')
        h.attrs['n_structural'] = written
    vcf.close()
    manifest['n_S2'] = counts
    manifest['fraction_structural'] = counts / written
    manifest.to_csv(tmp / 'splits.tsv', sep='\t', index=False)
    info = {'species': args.species, 'n_samples': n, 'records_read': seen, 'n_structural': written,
            'n_S2_full': int(counts[0]), 'n_masks': len(manifest), 'policy': POLICY,
            'smoke': args.max_records is not None, 'bcf': str(root / cfg['bcf']),
            'GT_layout': 'variants x samples; -1 missing, 0/1/2 ALT count',
            'mask_layout': 'variants x bytes, little bit order; mask_index in splits.tsv'}
    (tmp / 'summary.json').write_text(json.dumps(info, indent=2)+'\n')
    (tmp / 'DONE').write_text('SMOKE\n' if args.max_records is not None else 'FULL\n')
    tmp.rename(out)
    print(json.dumps(info, indent=2), flush=True)
    print('DONE:', out, flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--species', required=True, choices=['polar_bear','beluga'])
    p.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    p.add_argument('--threads', type=int, default=2)
    p.add_argument('--max-records', type=int, default=None)
    a = p.parse_args()
    require(a.max_records is None or a.max_records > 0, '--max-records must be positive')
    build(a)

if __name__ == '__main__':
    main()
