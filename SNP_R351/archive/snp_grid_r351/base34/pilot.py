#!/usr/bin/env python3
"""Pilot: training-only random and allele-frequency contrast ranking, inner validation only."""
import argparse
import importlib.util
import json
from pathlib import Path
import h5py
import numpy as np
import pandas as pd

METHODS=('random','max_delta_AF','mean_pairwise_delta_AF')

def top_merge(old, rows, scores, k):
    # Deterministic total order: descending score, ascending structural index.
    if old is not None:
        rows=np.concatenate((old[0],rows)); scores=np.concatenate((old[1],scores))
    if len(rows)>k:
        cut=np.partition(scores,len(scores)-k)[len(scores)-k]
        greater=np.flatnonzero(scores>cut); ties=np.flatnonzero(scores==cut)
        ties=ties[np.argsort(rows[ties],kind='stable')[:k-len(greater)]]
        idx=np.concatenate((greater,ties)); rows,scores=rows[idx],scores[idx]
    order=np.lexsort((rows,-scores))
    return rows[order],scores[order]

def rank_scores(ac,an,rng):
    p=ac/an; k=p.shape[1]
    ii,jj=np.triu_indices(k,1)
    delta=np.abs(p[:,ii]-p[:,jj])
    return {'random':rng.random(len(p)), 'max_delta_AF':np.ptp(p,axis=1), 'mean_pairwise_delta_AF':delta.mean(axis=1)}

def predict_curve(gtrain,gtest,labels,names,sizes):
    # Equal class prior; Jeffreys-smoothed allele frequencies; missing test calls contribute zero log-likelihood.
    logL=[]
    for p in names:
        x=gtrain[:,labels==p]; ac=np.maximum(x,0).sum(axis=1); an=2*(x>=0).sum(axis=1)
        if np.any(an==0): raise ValueError('No training calls')
        f=(ac+0.5)/(an+1)
        g=gtest
        ll=np.where(g==0,2*np.log1p(-f[:,None]),np.where(g==1,np.log(2)+np.log(f[:,None])+np.log1p(-f[:,None]),np.where(g==2,2*np.log(f[:,None]),0)))
        logL.append(ll)
    cumulative=np.cumsum(np.stack(logL,axis=2),axis=0)
    for size in sizes:
        ll=cumulative[size-1]; calls=(gtest[:size]>=0).sum(axis=0)
        # Do not silently give tied/no-information samples to the first class.
        tie=(np.isclose(ll,ll.max(axis=1,keepdims=True),rtol=0,atol=1e-10)).sum(axis=1)!=1
        pred=np.asarray(names,dtype=object)[ll.argmax(axis=1)]; pred[tie | (calls==0)]='UNASSIGNED'
        yield size,pred,calls

def main():
    ap=argparse.ArgumentParser(description=__doc__); ap.add_argument('--species',choices=['polar_bear','beluga'],required=True); ap.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[1]); ap.add_argument('--split',default='r01_o01_i01'); ap.add_argument('--max-panel',type=int,default=5000); ap.add_argument('--seed',type=int,default=42); args=ap.parse_args()
    root=args.root.resolve(); species=args.species; r=root/'results'/species; cache=r/'02_genotypes/s2'
    if (cache/'DONE').read_text().strip()!='FULL': raise ValueError('Incomplete cache')
    config=json.loads((root/'configs/project.json').read_text())
    splits=pd.read_csv(cache/'splits.tsv',sep='\t'); match=splits[splits.split==args.split]
    if len(match)!=1 or int(match.inner_fold.iloc[0])==0: raise ValueError('Pilot accepts inner splits only; no outer test')
    row=match.iloc[0]; idx=int(row.mask_index); expected=int(row.n_S2)
    sizes=[v for v in [1,2,3,5,10,15,20,30,40,50,75,100,150,200,300,500,750,1000,2000,5000] if v<=min(args.max_panel,expected)]
    if not sizes: raise ValueError('Empty panel sizes')
    k=max(sizes)
    samples=pd.read_csv(cache/'samples.tsv',sep='\t',dtype={'sample_id':str}); pops=samples.population.to_numpy(); names=sorted(set(pops))
    cv=pd.read_csv(r/'03_cv_splits/cv_splits.tsv',sep='\t',dtype={'sample_id':str}); frame=cv[(cv.repeat==row['repeat'])&(cv.outer_fold==row.outer_fold)&(cv.inner_fold==row.inner_fold)]
    tr=frame[frame.role=='inner_train']; va=frame[frame.role=='inner_validation']; outer=cv[(cv.repeat==row['repeat'])&(cv.outer_fold==row.outer_fold)&(cv.role=='outer_test')]
    train=np.sort(tr.matrix_index.to_numpy(dtype=int)); val=np.sort(va.matrix_index.to_numpy(dtype=int))
    if len(set(train))!=len(train) or len(set(val))!=len(val) or set(train)&set(val) or (set(train)|set(val))&set(outer.matrix_index): raise ValueError('Invalid split membership')
    if set(tr.relatedness_group)&set(va.relatedness_group): raise ValueError('Relatedness leakage')
    if set(pops[train])!=set(names) or set(pops[val])!=set(names): raise ValueError('Missing class')
    out=r/'05_rankings'/'pilot'/args.split; tmp=out.with_name(out.name+'.partial')
    if out.exists() or tmp.exists(): raise FileExistsError(f'Inspect existing {out} or {tmp}')
    tmp.mkdir(parents=True)
    # Reuse actual existing module, not a second frequency implementation.
    spec=importlib.util.spec_from_file_location('population_stats',root/'scripts/06_population_stats.py'); mod=importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    rng=np.random.default_rng(args.seed); best={m:None for m in METHODS}; seen=0
    with h5py.File(cache/'genotypes.h5','r') as h:
        if h['sample_ids'].asstr()[:].tolist()!=samples.sample_id.tolist() or not np.array_equal(np.flatnonzero(h['train_membership'][:,idx]),train): raise ValueError('Cache membership mismatch')
        for rows,ac,an in mod.iter_population_counts(cache,args.split):
            for m,s in rank_scores(ac,an,rng).items(): best[m]=top_merge(best[m],rows,s,k)
            seen+=len(rows)
        if seen!=expected: raise ValueError(f'Ranked {seen} != {expected}')
        metrics=[]; predictions=[]; chroms=h['chrom_names'].asstr()[:]
        for m,(rows,scores) in best.items():
            order=np.argsort(rows); inverse=np.argsort(order); rr=rows[order]
            # h5py requires sorted, unique fancy indices. Reorder to ranking afterwards.
            def take(key): return h[key][rr][inverse]
            pd.DataFrame({'rank':np.arange(1,len(rows)+1),'row_index':rows,'score':scores,'chrom':chroms[take('chrom_code')],'pos':take('pos'),'ref':take('ref').astype(str),'alt':take('alt').astype(str)}).to_csv(tmp/f'{m}.tsv',sep='\t',index=False)
            g=take('gt'); truth=pops[val]
            for size,pred,calls in predict_curve(g[:,train],g[:,val],pops[train],names,sizes):
                recalls={p:float(np.mean(pred[truth==p]==p)) for p in names}
                metrics.append({'method':m,'panel_size':size,'accuracy':float(np.mean(pred==truth)),'balanced_accuracy':float(np.mean(list(recalls.values()))),'min_recall':min(recalls.values()),'n_unassigned':int((pred=='UNASSIGNED').sum()),'mean_test_call_rate':float(np.mean(calls/size)),**{'recall_'+p:v for p,v in recalls.items()}})
                predictions.extend({'method':m,'panel_size':size,'sample_id':samples.sample_id.iloc[j],'truth':pops[j],'prediction':p,'n_called':int(c)} for j,p,c in zip(val,pred,calls))
    pd.DataFrame(metrics).to_csv(tmp/'metrics.tsv',sep='\t',index=False); pd.DataFrame(predictions).to_csv(tmp/'predictions.tsv',sep='\t',index=False)
    (tmp/'parameters.json').write_text(json.dumps({'species':species,'split':args.split,'n_train':len(train),'n_validation':len(val),'n_ranked':seen,'sizes':sizes,'seed':args.seed,'classifier':'equal-prior HWE genotype likelihood using Jeffreys-smoothed training AF; missing calls ignored; unassigned ties','LD_filter':False,'warning':'Single inner-fold pilot; no outer test or final performance estimate'},indent=2)+'\n')
    (tmp/'DONE').write_text('PILOT\n'); tmp.rename(out); print(pd.DataFrame(metrics).to_string(index=False)); print('DONE:',out)
if __name__=='__main__': main()
