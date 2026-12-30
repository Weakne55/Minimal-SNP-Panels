"""Integration check of replay logic with a synthetic substitute for the server file system."""
import sys,tempfile
from pathlib import Path
from types import SimpleNamespace
import numpy as np,pandas as pd
import replay as r
with tempfile.TemporaryDirectory() as tmp:
    r.home=Path(tmp)/'SNP_R351'
    sp,s='beluga','r01_o01_i00'
    directory=r.home/'results'/sp/'outer'
    cached=r.home.parent/'results'/sp/'08_validation/grid_complete_r35'/s/'prepared'
    cached.mkdir(parents=True)
    for k in ['rankings','panels','scores','predictions']:
        (directory/k).mkdir(parents=True)
    rng=np.random.default_rng(42)
    ids=np.arange(1000)
    mat=rng.binomial(2,.5,(1000,48)).astype('i1')
    np.savez(cached/'inputs.npz',gt=mat,rows=ids)
    y=np.tile(['A','B','C','D'],12); samples=pd.DataFrame({'sample_id':['x'+str(i) for i in range(48)]})
    dummy=SimpleNamespace(names=np.unique(y),samples=samples,train=np.arange(40),val=np.arange(40,48),y=y[:40],pops=y,take=lambda key,idx:mat[idx],close=lambda:None)
    r.Data=lambda *args:dummy
    raw=pd.DataFrame({name:ids for name in r.RANKS})
    for k in ('rankings','panels'):
        raw.to_csv(directory/k/(s+'.tsv.gz'),sep='\t',index=False)
    h=r.score_all(pd.DataFrame(mat.T[:40]),pd.Series(y[:40]))
    table=h.reset_index().melt(id_vars='row_index',var_name='ranking',value_name='score')
    table['rank']=table.row_index+1
    table.to_csv(directory/'scores'/(s+'.tsv.gz'),sep='\t',index=False)
    keys=r.grid_keys()
    np.savez(directory/'predictions'/(s+'.npz'),**{k:keys[k].to_numpy(dtype=int if k=='panel_size' else str) for k in keys},
             classes=dummy.names,truth=np.tile(np.arange(4),2),predictions=np.zeros((len(keys),8),dtype='u1'),eval_ids=samples.sample_id.values[40:].astype(str))
    r.replay(sp,s,[('js_hwe','global05',m,40) for m in r.MODELS],directory)
    df=r.read(directory/'scores.tsv')
    assert df.different.sum()==0 and len(df)==61 and len(r.read(directory/'replay.tsv'))==30
    print('Smoke test OK. Predictions in this fixture are dummy zeros.')
