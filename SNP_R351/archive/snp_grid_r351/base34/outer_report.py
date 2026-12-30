#!/usr/bin/env python3
"""One outer prediction per individual per repeat for each locked target."""
from pathlib import Path
import pandas as pd
import numpy as np
import grid,outer
from verify import load_fold
def main():
    root=Path.cwd(); out=root/'reports'/grid.RUN;out.mkdir(parents=True,exist_ok=True)
    for sp in grid.SPECIES:
        r=root/'results'/sp; ss=pd.read_csv(r/'02_genotypes/s2/splits.tsv',sep='\t');ss=ss[(ss.inner_fold==0)&(ss.split!='full')]
        allpred=[]; choices=[]
        for row in ss.itertuples():
            q=r/'08_validation'/grid.RUN/row.split/'outer'
            m,ids,names,truth,predictions=load_fold(root,sp,row.split,q)
            cf=pd.read_csv(q/'choices.tsv',sep='\t')
            grid.req(set(cf.target)==set(outer.targets()) and len(cf)==len(outer.targets()),'Incomplete outer choices')
            cf['split']=row.split; choices.append(cf)
            labels=np.append(names,'UNASSIGNED')
            for t in cf.itertuples():
                if not t.target_met_inner:continue
                ix=m[(m.ranking==t.ranking)&(m.ld==t.ld)&(m.classifier==t.classifier)&(m.panel_size==t.panel_size)].index
                grid.req(len(ix)==1,'Outer config missing')
                i=ix[0]; status=m.loc[i,'status']
                grid.req(status==t.status,'Refit status mismatch')
                if status not in ['ok','nonconverged']:continue
                for ID,y,pred in zip(ids,truth,predictions[i]):
                    allpred.append(dict(target=t.target,repeat=row.repeat,outer_fold=row.outer_fold,sample_id=ID,truth=labels[y],prediction=labels[pred],status=status,panel_size=t.panel_size,ranking=t.ranking,ld=t.ld,classifier=t.classifier))
        ch=pd.concat(choices,ignore_index=True); ch.to_csv(out/f'{sp}_outer_choices.tsv',sep='\t',index=False)
        df=pd.DataFrame(allpred,columns=['target','repeat','outer_fold','sample_id','truth','prediction','status','panel_size','ranking','ld','classifier']);df.to_csv(out/f'{sp}_outer_predictions.tsv.gz',sep='\t',index=False,compression='gzip')
        grid.req(not df.duplicated(['target','repeat','sample_id']).any(),'Duplicate outer test prediction')
        cohort=set(pd.read_csv(r/'02_genotypes/s2/samples.tsv',sep='\t',dtype={'sample_id':str}).sample_id); rec=[]
        groups={(t,r):g for (t,r),g in df.groupby(['target','repeat'])}
        for target in outer.targets():
            for rep in range(1,6):
                f=groups.get((target,rep),df.iloc[:0])
                complete=set(f.sample_id)==cohort and f.outer_fold.nunique()==4 and f.status.eq('ok').all()
                d=dict(target=target,repeat=rep,n_test=len(f),complete=complete)
                if complete:
                    d.update(grid.fast_metrics(f.truth.to_numpy(),f.prediction.to_numpy(),np.sort(f.truth.unique())))
                rec.append(d)
        f=pd.DataFrame(rec)
        metrics=['balanced_accuracy','accuracy','min_recall','macro_f1','n_unassigned']+['recall_'+p for p in names]
        f=f.reindex(columns=['target','repeat','n_test','complete']+metrics)
        f.to_csv(out/f'{sp}_outer_repeat.tsv',sep='\t',index=False)
        m=f.groupby('target').agg(n_complete=('complete','sum'),BA_sd=('balanced_accuracy','std'),**{('BA' if x=='balanced_accuracy' else x):(x,'mean') for x in metrics}).reset_index()
        m.loc[m.n_complete!=5,m.columns[2:]]=np.nan
        m.to_csv(out/f'{sp}_outer_summary.tsv',sep='\t',index=False)
        good=df[df.status.eq('ok')]
        good.groupby(['target','repeat','truth','prediction']).size().rename('n').reset_index().to_csv(out/f'{sp}_confusion_counts.tsv.gz',sep='\t',index=False)
        print(sp,'complete policies',(m.n_complete==5).sum(),'/',len(m),flush=True)
    import outer_html
    outer_html.render(out)
if __name__=='__main__':main()
