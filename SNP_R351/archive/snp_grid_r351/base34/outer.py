#!/usr/bin/env python3
"""Locked outer evaluation AFTER all inner configurations have been evaluated."""
import argparse,json,time,shutil
from pathlib import Path
import numpy as np
import pandas as pd
import engine as e
import grid,extend,verify
from verify import load_fold

TARGETS={'P80':(.8,.7),'P90':(.9,.8),'P95':(.95,.9),'P99':(.99,.95)}

def targets():
    return ['BEST',*TARGETS,*['BEST__'+m for m in grid.MODES],
            *['MODEL__'+c for c in grid.CLASSES],
            *['LD__'+m+'__'+c for c in grid.CLASSES for m in grid.MODES],
            *['SIZE__'+str(n)+'__'+c for c in grid.CLASSES for n in grid.SIZES]]

def select(d):
    src=d.splits[(d.splits['repeat']==d.row['repeat'])&(d.splits.outer_fold==d.row.outer_fold)&(d.splits.inner_fold>0)]
    grid.req(len(src)==3,'Expected 3 inner folds')
    candidates=[]
    for mode in grid.MODES:
        for tier in ['small','large']:
            frames=[]; held=[]
            for row in src.itertuples():
                q=d.r/'08_validation'/grid.RUN/row.split/'grid'/mode/tier
                f,ids,names,truth,pred=load_fold(d.root,d.species,row.split,q,mode,tier)
                grid.req(np.array_equal(names,d.names),'Class mismatch')
                grid.req(set(f.classifier)==set(grid.CLASSES),'Unexpected classifier before outer selection')
                held.extend(ids.tolist())
                keep=f.status.eq('ok').to_numpy()
                f=f.loc[keep,grid.KEY].copy(); f['valid']=1
                for j,p in enumerate(d.names):
                    f['n_'+p]=int((truth==j).sum()); f['tp_'+p]=(pred[keep][:,truth==j]==j).sum(1)
                frames.append(f)
            grid.req(sorted(held)==sorted(d.samples.sample_id.iloc[d.train].tolist()),'Three validation sets must partition outer train')
            f=pd.concat(frames,ignore_index=True).groupby(grid.KEY,sort=False).sum(numeric_only=True).reset_index()
            f=f[f.valid==3].copy()
            rr=[]
            for pop in d.names:
                f['recall_'+pop]=f['tp_'+pop]/f['n_'+pop]; rr.append('recall_'+pop)
            f['inner_BA']=f[rr].mean(1); f['inner_min_recall']=f[rr].min(1)
            candidates.append(f[grid.KEY+['inner_BA','inner_min_recall']])
    f=pd.concat(candidates,ignore_index=True)
    f=f.loc[~f.ranking.str.startswith('random')].copy()
    grid.req(len(f)>0 and not f.duplicated(grid.KEY).any(),'No complete distinct inner candidates')
    def best(q): return q.sort_values(['inner_BA','inner_min_recall','panel_size','ranking','ld','classifier'],ascending=[False,False,True,True,True,True]).iloc[0].to_dict()
    picks=[{'target':'BEST',**best(f),'target_met_inner':True}]
    for k,(ba,mr) in TARGETS.items():
        q=f[(f.inner_BA>=ba-1e-12)&(f.inner_min_recall>=mr-1e-12)]
        if q.empty: picks.append({'target':k,'target_met_inner':False})
        else: picks.append({'target':k,**best(q[q.panel_size==q.panel_size.min()]),'target_met_inner':True})
    # One deterministic stable ordering for every family. No test outcome enters these choices.
    ordered=f.sort_values(['inner_BA','inner_min_recall','panel_size','ranking','ld','classifier'],ascending=[False,False,True,True,True,True])
    for keys,tag in [(['ld'],'BEST'),(['classifier'],'MODEL'),(['ld','classifier'],'LD'),(['panel_size','classifier'],'SIZE')]:
        for row in ordered.drop_duplicates(keys).to_dict('records'):
            name='__'.join([tag]+[str(row[key]) for key in keys])
            picks.append(dict(row,target=name,target_met_inner=True))
    by_name={q['target']:q for q in picks}
    grid.req(len(by_name)==len(picks) and set(by_name)<=set(targets()),'Bad target names')
    return [by_name.get(t,dict(target=t,target_met_inner=False)) for t in targets()],f

def main():
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path.cwd());p.add_argument('--species',choices=grid.SPECIES,required=True);p.add_argument('--split',required=True);a=p.parse_args()
    d=e.Data(a.root,a.species,a.split)
    try:
        grid.req(d.split!='full' and int(d.row.inner_fold)==0,'Only outer folds allowed')
        path=grid.workdir(d)/'outer'; sig=grid.signature(d)
        if grid.check_done(path,sig): print('SKIP',path,flush=True);return
        picks,allc=select(d) # no outer genotype has been used for selection
        old=d.r/'08_validation'/'grid_verified_r32'/d.split
        if (old/'rank/DONE').is_file(): extend.prepare(d,rank_only=True)
        else: grid.rank(d)
        ranks=grid.load_rank(d); allr,allg,allc0,allp=grid.candidate_data(d)
        tmp=grid.begin(path); start=time.time()
        try:
            allc.to_csv(tmp/'inner_selection.tsv.gz',sep='\t',index=False,compression='gzip')

            selected=[x for x in picks if x['target_met_inner']]
            frames=[]; preds=[]; panels={}; memo={}; prior={}
            if (old/'outer/DONE').is_file():
                old_path,old_sig=extend.original(d,'outer',list(json.loads((old/'outer/parameters.json').read_text())['checksums']))
                oldf,_,_,_,oldp=verify.check_result(d,old_path,expected_legacy=old_sig)
                with np.load(old_path/'panels.npz',allow_pickle=False) as z:
                    for idx,row in oldf.iterrows():
                        k=tuple(row[x] for x in grid.KEY)
                        if row['classifier'] in grid.BASE_MODELS and row.status=='ok':
                            prior[k]=(row.to_dict(),oldp[idx],z[row.ranking+'__'+row.ld])

            for mode in sorted({x['ld'] for x in selected}):
                wanted={x['ranking'] for x in selected if x['ld']==mode}
                ms={}
                for name in sorted(wanted):
                    rr,sc=ranks[name]; ix=grid.locate(allr,rr); g=allg[ix][:,d.train]; c=allc0[ix]; pos=allp[ix]
                    ms[name]=grid.subset(d,rr,sc,mode,g,c,pos)
                    panels[name+'__'+mode]=ms[name]
                configs={(x['ranking'],x['classifier'],int(x['panel_size'])) for x in selected if x['ld']==mode}
                cached=[]; oldpr=[]
                for name,c,n in sorted(configs):
                    hit=prior.get((name,mode,c,n))
                    if hit is None:continue
                    record,pred,previous=hit
                    grid.req(np.array_equal(previous[:n],ms[name][:n]) and len(ms[name])>=n,'R32 outer panel mismatch')
                    cached.append(dict(record,origin='R32')); oldpr.append(pred); configs.remove((name,c,n))
                if cached: frames.append(pd.DataFrame(cached)); preds.append(np.stack(oldpr))
                if configs:
                    f,pr=grid.evaluate(d,ms,mode,configs=configs,memo=memo)
                    f['origin']='R34'; frames.append(f); preds.append(pr)
            f=pd.concat(frames,ignore_index=True); pr=np.concatenate(preds,axis=0)
            pd.DataFrame(picks).merge(f[grid.KEY+['status']],how='left',on=grid.KEY,validate='many_to_one').fillna({'status':'inner_target_unmet'}).to_csv(tmp/'choices.tsv',sep='\t',index=False)
            f.to_csv(tmp/'metrics.tsv.gz',sep='\t',index=False,compression='gzip')
            np.savez_compressed(tmp/'predictions.npz',predictions=pr,eval_ids=d.samples.sample_id.iloc[d.val].to_numpy(dtype=str),truth=np.searchsorted(d.names,d.pops[d.val]).astype(np.uint8),classes=d.names,ranking=f.ranking.to_numpy(dtype=str),ld=f.ld.to_numpy(dtype=str),classifier=f.classifier.to_numpy(dtype=str),panel_size=f.panel_size.to_numpy(int))
            np.savez_compressed(tmp/'panels.npz',**panels)
            panel_frames=[]
            rows_all=np.unique(np.concatenate([panels[row.ranking+'__'+row.ld][:int(row.panel_size)] for row in f.itertuples()]))
            catalogue=d.metadata(rows_all).set_index('row_index',drop=False)
            for row in f.itertuples():
                name=row.ranking+'__'+row.ld; rows=panels[name][:int(row.panel_size)]
                if len(rows)==int(row.panel_size):
                    tab=catalogue.loc[rows].copy(); tab['rank']=np.arange(1,len(rows)+1)
                    for key in grid.KEY:tab[key]=getattr(row,key)
                    panel_frames.append(tab)
            if panel_frames:
                pd.concat(panel_frames,ignore_index=True).to_csv(tmp/'selected_panels.tsv.gz',sep='\t',index=False,compression='gzip')
            grid.commit(tmp,path,sig,{'elapsed_seconds':time.time()-start,'selection':'Only corresponding 3 inner folds, pooled per-class recall, no outer-driven fallback'})
        except BaseException:shutil.rmtree(tmp,ignore_errors=True);raise
    finally:d.close()
if __name__=='__main__': main()
