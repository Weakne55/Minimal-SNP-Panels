#!/usr/bin/env python3
"""Read-only validation of all CV memberships and every S2 mask bit."""
import argparse,json,sys,time
from pathlib import Path
import numpy as np
import pandas as pd
import h5py
import engine as e
import s2_reference as s2
from grid import versions,SPECIES,CLASSES,supported,req

def preflight(root,species):
    cfg=json.loads((root/'configs/project.json').read_text())
    c=root/'results'/species/'02_genotypes/s2'
    s=pd.read_csv(c/'samples.tsv',sep='\t',dtype={'sample_id':str,'relatedness_group':str})
    m=pd.read_csv(c/'splits.tsv',sep='\t')
    req((c/'DONE').read_text().strip()=='FULL','Not production S2')
    info=json.loads((c/'summary.json').read_text()); req(info['policy']==s2.POLICY,'Unexpected S2 policy')
    req(len(s)==cfg['species'][species]['n_reference_samples'] and s.population.value_counts().to_dict()==cfg['species'][species]['populations'],'Sample/population count mismatch')
    req(not s[['sample_id','relatedness_group','population']].isna().any().any(),'Missing sample ID, group or label')
    req(s.matrix_index.tolist()==list(range(len(s))) and s.sample_id.is_unique,'Invalid sample order')
    exp,mem=s2.load_splits(root,species,s,cfg)
    req(len(m)==81 and np.array_equal(m[exp.columns].to_numpy(),exp.to_numpy()),'Split manifest mismatch')
    # All roles, partition completeness, classes and relatedness checked by original load_splits.
    sel=s2.S2(s.population.to_numpy(),mem)
    for pop,_,_,n in sel.groups: req(np.array_equal(n,m['n_train_'+pop]),'Population training count mismatch')
    count=np.zeros(81,np.int64); start=time.time()
    with h5py.File(c/'genotypes.h5','r') as h:
        M=len(h['gt']); req(M==info['n_structural'] and h['gt'].shape==(M,len(s)) and h['s2_mask'].shape==(M,11),'HDF5 dimensions')
        req(h['sample_ids'].asstr()[:].tolist()==s.sample_id.tolist() and np.array_equal(h['train_membership'][:],mem),'HDF5 membership or sample order mismatch')
        req(all(h[k].shape==(M,) for k in ('pos','ref','alt','chrom_code')) and len(h['chrom_names'])>0,'Missing SNP metadata')
        req(h.attrs.get('species',species)==species and h.attrs.get('mask_bitorder','little')=='little','Wrong species or mask layout')
        req(h['gt'].dtype==np.int8,'Unexpected GT type')
        for q in range(0,M,8192):
            end=min(q+8192,M); g=h['gt'][q:end]
            req(np.all((g>=-1)&(g<=2)),'GT code violation')
            keep,_,_,_,_=sel.calculate(g)
            # Complete recomputation of train-only eligibility from genotype data.
            req(np.array_equal(np.packbits(keep,axis=1,bitorder='little'),h['s2_mask'][q:end]),f'S2 mask mismatch at row {q}')
            count+=keep.sum(0,dtype=np.int64)
            if q//1000000!=end//1000000: print('PREFLIGHT',species,end,'/',M,flush=True)
        req(np.array_equal(count,m.n_S2.to_numpy()),'S2 total mismatch')
        req(np.all(count>0),'Empty S2 mask')
    print('PREFLIGHT PASS',species,'81 masks, full recomputation',time.time()-start,flush=True)
    return {'species':species,'n_samples':len(s),'structural':M,'n_masks':81,'elapsed_seconds':time.time()-start}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path.cwd());a=p.parse_args()
    print('VERSIONS',json.dumps(versions()),flush=True)
    print('CLASSIFIERS',json.dumps({c:supported(c) for c in CLASSES}),flush=True)
    for s in SPECIES: preflight(a.root,s)
