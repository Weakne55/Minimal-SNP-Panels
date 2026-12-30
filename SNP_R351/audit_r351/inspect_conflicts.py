"""Find entire conflicting groups. Re-evaluate nested selection under alternative historical predictions."""
from pathlib import Path
import numpy as np,pandas as pd,sys,itertools
sys.path.insert(0,str(Path.cwd()))
from src.config import grid_keys, RANKS, GRID
from src.metrics.classification import batch
from src.validation.selection import choose
out=Path(__file__).resolve().parent
d=pd.read_csv(out/'differences.tsv.gz',sep='\t')
cases=d[d.type=='ordered']
keys=grid_keys()
rows=[];results=[]
for sp in cases.species.unique():
    base=Path('results')/sp
    ch=pd.read_csv(base/'nested/choices.tsv.gz',sep='\t')
    c=cases[cases.species==sp]
    for prefix,v in c.groupby(c.split.str[:7]):
        pred=[]; truth=[]; alt=[]
        for i in [1,2,3]:
            s=prefix+f'_i0{i}'
            with np.load(base/'inner/predictions'/(s+'.npz'),allow_pickle=False) as z:
                p=z['predictions']; y=z['truth']; names=z['classes']
            if s in v.split.values:
                f=pd.read_csv(base/'inner/metrics'/(s+'.tsv.gz'),sep='\t')
                L={l:pd.read_csv(base/'inner'/t/(s+'.tsv.gz'),sep='\t') for l,t in zip(GRID['ld'],['rankings','panels'])}
                seen=set()
                for r in v[v.split==s].itertuples():
                    ids=tuple(L[r.ld1][r.ranking1].iloc[:r.size])
                    if ids in seen:continue
                    seen.add(ids)
                    subset=keys[(keys.panel_size==r.size)&(keys.classifier==r.classifier)]
                    ix=[q.Index for q in subset.itertuples() if tuple(L[q.ld][q.ranking].iloc[:r.size])==ids]
                    variants=np.unique(p[ix],axis=0)
                    assert len(variants)>1
                    alt.append((i-1,ix,variants))
                    for j in ix:
                        t=f.loc[j]
                        rows.append([sp,s,r.size,','.join(map(str,ids)),t.ranking,t.ld,t.classifier,t.origin,t.source_status,t.balanced_accuracy,t.min_recall,int(np.where((variants==p[j]).all(1))[0][0])])
            pred.append(p);truth.append(y)
        y=np.concatenate(truth)
        def select(parts):
            return choose(pd.concat([keys,batch(y,np.concatenate(parts,axis=1),names)],axis=1))
        initial=select(pred)
        for t in ch[(ch.split==prefix+'_i00')&(ch.status=='ok')].itertuples():
            assert tuple(keys.loc[initial[t.target]])==(t.ranking,t.ld,t.classifier,t.panel_size)
        for turn,idx in enumerate(itertools.product(*[range(len(g[2])) for g in alt])):
            pp=[p.copy() for p in pred]
            for (i,ix,variants),j in zip(alt,idx):pp[i][ix]=variants[j]
            choice=select(pp)
            diff=[name for name in initial if choice[name]!=initial[name]]
            results.append([sp,prefix,turn,len(alt),len(initial),len(diff),'|'.join(diff)])
cols='species split size ids ranking ld classifier origin source_status BA min_recall variant'.split()
a=pd.DataFrame(rows,columns=cols)
b=pd.DataFrame(results,columns='species outer scenario groups targets changed changed_targets'.split())
a.to_csv(out/'conflicts.tsv',sep='\t',index=False)
b.to_csv(out/'sensitivity.tsv',sep='\t',index=False)
print(a.groupby(['split','size','ids']).agg({'ranking':'count','variant':'nunique','origin':'unique'}).to_string())
print(b.to_string(index=False))
