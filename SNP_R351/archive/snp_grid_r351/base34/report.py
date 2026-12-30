#!/usr/bin/env python3
"""Compact repeat-level aggregation and offline atlas. No model fits."""
import argparse,json,os
from pathlib import Path
import numpy as np
import pandas as pd
from verify import load_fold
from grid import CLASSES,SPECIES,MODES,SIZES,KEY,RUN,req,sha
BASE=['species']+KEY

def aggregate(root,mode,tier):
    out=root/'reports'/RUN; out.mkdir(parents=True,exist_ok=True)
    for species in SPECIES:
        r=root/'results'/species
        sp=pd.read_csv(r/'02_genotypes/s2/splits.tsv',sep='\t')
        sp=sp[sp.inner_fold>0]
        req(len(sp)==60 and sp.split.is_unique,'Expected 60 inner folds')
        frames=[]
        for row in sp.itertuples():
            src=r/'08_validation'/RUN/row.split/'grid'/mode/tier
            f,ids,names,truth,pred=load_fold(root,species,row.split,src,mode,tier)
            ok=f.status.eq('ok').to_numpy()
            for j,p in enumerate(names):
                n=int(np.sum(truth==j)); f['n_'+p]=np.where(ok,n,0)
                tp=(pred[:,truth==j]==j).sum(1)
                f['tp_'+p]=np.where(ok,tp,0)
            f['n_eval']=np.where(ok,len(truth),0)
            f['correct']=np.where(ok,(pred==truth[None,:]).sum(1),0)
            f['unassigned']=np.where(ok,(pred==len(names)).sum(1),0)
            f['constant']=f.status.eq('constant_features').astype(int)
            f['repeat']=row.repeat; f['ok']=f.status.eq('ok').astype(int); f['nonconverged']=f.status.eq('nonconverged').astype(int)
            f['insufficient']=f.status.eq('insufficient_candidates').astype(int)
            f['missing_dep']=f.status.eq('dependency_missing').astype(int); f['cap']=f.status.eq('size_cap').astype(int)
            cols=BASE+['repeat','constant','ok','nonconverged','insufficient','missing_dep','cap','n_eval','correct','unassigned']+[x for x in f if x.startswith(('n_','tp_')) and x not in ('n_eval','n_unassigned')]
            frames.append(f[cols])
        df=pd.concat(frames,ignore_index=True)
        agg=df.groupby(BASE+['repeat'],sort=False,observed=True).sum(numeric_only=True).reset_index()
        pops=[x[3:] for x in agg if x.startswith('tp_')]
        rr=[]
        for pop in pops:
            v=agg['tp_'+pop]/agg['n_'+pop].replace(0,np.nan); agg['recall_'+pop]=v; rr.append('recall_'+pop)
        agg['balanced_accuracy']=agg[rr].mean(1); agg['min_recall']=agg[rr].min(1); agg['accuracy']=agg.correct/agg.n_eval.replace(0,np.nan)
        agg['complete_repeat']=agg.ok.eq(12)
        agg.loc[~agg.complete_repeat,['balanced_accuracy','min_recall','accuracy']+rr]=np.nan
        p=out/f'{species}__{mode}__{tier}__repeat.tsv.gz'; temp=p.with_name(p.name+'.tmp'); agg.to_csv(temp,sep='\t',index=False,compression='gzip'); os.replace(temp,p)
        sumdf=agg.groupby(BASE,sort=False).agg(BA=('balanced_accuracy','mean'),BA_sd=('balanced_accuracy','std'),accuracy=('accuracy','mean'),min_recall=('min_recall','mean'),n_repeats=('complete_repeat','sum'),n_valid=('ok','sum'),nonconverged=('nonconverged','sum'),insufficient=('insufficient','sum'),missing_dep=('missing_dep','sum'),cap=('cap','sum'),constant=('constant','sum'),**{x:(x,'mean') for x in rr}).reset_index()
        # Do not present partial coverage as complete result.
        sumdf.loc[sumdf.n_repeats!=5,['BA','BA_sd','accuracy','min_recall']+rr]=np.nan
        p=out/f'{species}__{mode}__{tier}__summary.tsv.gz'; temp=p.with_name(p.name+'.tmp'); sumdf.to_csv(temp,sep='\t',index=False,compression='gzip');os.replace(temp,p)
        print('REPORT',species,mode,tier,len(sumdf),'full configs',int((sumdf.n_repeats==5).sum()),flush=True)
    build_atlas(out)

def build_atlas(out):
    files=sorted(out.glob('*__summary.tsv.gz'))
    if not files:return
    f=pd.concat([pd.read_csv(x,sep='\t') for x in files],ignore_index=True)
    req(set(f.classifier)==set(CLASSES),'Unexpected classifier in atlas data')
    req(not f.duplicated(BASE).any(),'Duplicate report configuration')
    # One row per config; a separate coverage table is always available.
    tmp=out/'atlas_data.tmp'; f.to_csv(tmp,sep='\t',index=False,compression='gzip'); os.replace(tmp,out/'atlas_data.tsv.gz')
    data={}
    for (sp,ld),g in f.groupby(['species','ld']):
        fields=['ranking','classifier','panel_size','BA','BA_sd','accuracy','min_recall','n_valid','n_repeats']
        data.setdefault(sp,{})[ld]=g[fields].round(6).astype(object).where(pd.notna(g[fields]),None).values.tolist()
    # Plotly JS bundled in this package if available; otherwise tables still delivered.
    vendor=Path(__file__).with_name('plotly.min.js')
    if not vendor.exists():
        print('No offline Plotly JS; atlas_data.tsv.gz still available',flush=True);return
    page=Path(__file__).with_name('atlas_template.html').read_text()
    page=page.replace('/*PLOTLY_JS*/',vendor.read_text()).replace('/*RESULT_DATA*/',json.dumps(data,ensure_ascii=False,allow_nan=False))
    tmp=out/'atlas.html.tmp';tmp.write_text(page);os.replace(tmp,out/'atlas.html')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path.cwd());p.add_argument('--mode',choices=MODES,required=True);p.add_argument('--tier',choices=['small','large'],required=True);a=p.parse_args(); aggregate(a.root,a.mode,a.tier)
