"""Run from SNP_R351 with python audit/check_saved.py. Results adjacent to script."""
from pathlib import Path
import numpy as np
import pandas as pd
from collections import defaultdict
import sys
sys.path.insert(0,str(Path.cwd()))
from src.config import GRID,MODELS,RANKS,grid_keys
from src.metrics.classification import batch

out=Path(__file__).resolve().parent
def read(path):
    return pd.read_csv(path,sep='\t',keep_default_na=False)
K=grid_keys()
rows=[]; equals=[]; issues=[]; valid=[]
pairs=[('af_variance','rms_delta_AF'),('mean_smoothed_delta_AF','tv_alleles'),('tv_alleles','wasserstein_hwe'),('bhattacharyya_alleles','bhattacharyya_hwe'),('kl_max_alleles','kl_max_hwe'),('jeffreys_alleles','jeffreys_hwe'),('chernoff_alleles','chernoff_hwe'),('renyi2_max_alleles','renyi2_max_hwe'),('private_allele_count','fixed_difference_count')]
for item in read('results/index.tsv').itertuples():
    sp,phase,s=item.species,item.stage,item.split
    base=Path('results')/sp/phase
    with np.load(base/'predictions'/(s+'.npz'),allow_pickle=False) as z:
        for c in K:
            np.testing.assert_array_equal(z[c],K[c])
        P=z['predictions']; Y=z['truth']; names=z['classes']
    assert (P<=len(names)).all()
    m=read(base/'metrics'/(s+'.tsv.gz'))
    for c in K: np.testing.assert_array_equal(m[c],K[c])
    assert m.status.eq('ok').all()
    values=batch(Y,P,names)
    np.testing.assert_allclose(values,m[values.columns],rtol=0,atol=1e-10)
    valid.append([sp,phase,s,len(P),P.size])
    mtx=np.vstack([read(base/k/(s+'.tsv.gz'))[RANKS].values.T for k in ('rankings','panels')])
    assert mtx.shape==(122,1000)
    assert np.all(np.diff(np.sort(mtx,axis=1),axis=1)>0)
    A=P.reshape(122,15,22,-1)
    BA=m.balanced_accuracy.values.reshape(122,15,22)
    for j,n in enumerate(GRID['sizes']):
        by_set=defaultdict(dict)
        for k,r in enumerate(mtx[:,:n]):
            by_set[np.sort(r).tobytes()].setdefault(r.tobytes(),[]).append(k)
        for how in ['ordered','reordered']:
            # For each exact order, compare repeats to first. For different orders, compare representatives to first.
            if how=='ordered':
                groups=[g for orders in by_set.values() for g in orders.values() if len(g)>1]
            else:
                groups=[[g[0] for g in orders.values()] for orders in by_set.values() if len(orders)>1]
            if not groups: continue
            idx=np.array([(g[0],x) for g in groups for x in g[1:]])
            a,b=idx.T
            mismatch=(A[a,:,j]!=A[b,:,j]).any(2)
            gaps=np.abs(BA[a,:,j]-BA[b,:,j])
            for t,model in enumerate(MODELS):
                rows.append([sp,phase,s,how,n,model,len(a),mismatch[:,t].sum(),(gaps[:,t]>1e-10).sum(),gaps[:,t].max()])
            if mismatch.any():
                for h,t in zip(*np.where(mismatch)):
                    u,v=idx[h]
                    issues.append([sp,phase,s,how,n,MODELS[t],RANKS[u%61],GRID['ld'][u//61],RANKS[v%61],GRID['ld'][v//61],BA[u,t,j],BA[v,t,j]])
        if n in [10,40,100,1000]:
            for l,ld in enumerate(GRID['ld']):
                for x,y in pairs:
                    u,v=[mtx[l*61+RANKS.index(k),:n] for k in (x,y)]
                    common=len(set(u)&set(v))
                    equals.append([sp,phase,s,n,ld,x,y,common==n,np.array_equal(u,v),common/(2*n-common)])
    if len(valid)%40==0:print('verified',len(valid),flush=True)
for name,data,head in [
 ('consistency',rows,'species stage split type size classifier comparisons differing_predictions differing_BA max_abs_BA'),
 ('differences',issues,'species stage split type size classifier ranking1 ld1 ranking2 ld2 BA1 BA2'),
 ('equivalent',equals,'species stage split size ld ranking1 ranking2 same_set same_order jaccard'),
 ('coverage',valid,'species stage split rows predictions')]:
    df=pd.DataFrame(data,columns=head.split())
    df.to_csv(out/(name+'.tsv.gz'),sep='\t',index=False)
    if name=='consistency':print(df.groupby(['type','classifier']).agg({'comparisons':'sum','differing_predictions':'sum','differing_BA':'sum','max_abs_BA':'max'}))
    if name=='coverage':print(df.sum(numeric_only=True))
