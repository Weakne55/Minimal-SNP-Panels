"""Read and validate one saved fold against the current CV and source data."""
import json
import numpy as np
import pandas as pd
import grid
from grid import req
import engine as e

def check_result(d,path,mode=None,tier=None,*,expected_legacy=None):
    req(grid.check_done(path,grid.signature(d) if expected_legacy is None else expected_legacy),f'Incomplete fold {path}')
    f=pd.read_csv(path/'metrics.tsv.gz',sep='\t')
    req(not f.duplicated(grid.KEY).any() and set(f.split)=={d.split} and set(f.species)=={d.species},f'Bad identity {path}')
    expected_models=grid.CLASSES if expected_legacy is None else expected_legacy['classifiers']
    req(set(f.classifier)<=set(expected_models),'Unexpected classifier')
    if mode is not None:
        req(set(f.ld)=={mode},'Wrong LD mode')
        sizes=[s for s in (grid.SIZES if expected_legacy is None else expected_legacy['sizes']) if (s<=100)==(tier=='small')]
        with np.load(path/'panels.npz',allow_pickle=False) as panels:
            methods=set(panels.files)
            req(set(f.ranking)==methods and set(f.classifier)==set(expected_models) and set(f.panel_size)==set(sizes) and len(f)==len(methods)*len(expected_models)*len(sizes),'Incomplete grid keys')
            rank_meta=json.loads((path.parents[2]/'rank/parameters.json').read_text())
            req(len(methods)==rank_meta['rankings'],'Missing rankings')
            if expected_legacy is None: req(methods==set(grid.RANKS),'Incorrect ranking set')
    with np.load(path/'predictions.npz',allow_pickle=False) as z:
        for k in grid.KEY:
            req(np.array_equal(z[k],f[k].to_numpy()),f'Misaligned {k} in {path}')
        ids=z['eval_ids']; names=z['classes']; truth=z['truth']; pred=z['predictions']
    req(ids.tolist()==d.samples.sample_id.iloc[d.val].tolist(),f'Evaluation ID/order mismatch {path}')
    req(np.array_equal(names,d.names) and np.array_equal(truth,np.searchsorted(d.names,d.pops[d.val])),f'Labels mismatch {path}')
    req(pred.shape==(len(f),len(ids)),f'Prediction shape mismatch {path}')
    req(set(f.status)<={'ok','nonconverged','size_cap','insufficient_candidates','constant_features','dependency_missing','numerical_failure'},'Unknown fit status')
    req(not f.status.isin(['numerical_failure','size_cap']).any(),'Invalid status')
    valid=f.status.isin(['ok','nonconverged']).to_numpy(); k=len(names)
    req(np.all(pred[valid]<=k) and np.all(pred[~valid]==255),f'Invalid prediction code {path}')
    pp=pred[valid]
    def check(field,x):
        req(np.allclose(f.loc[valid,field].to_numpy(float),x,rtol=0,atol=1e-10),f'Prediction/metric mismatch {field} in {path}')
    recalls=[]; f1=[]
    for j,p in enumerate(names):
        n=(truth==j).sum(); req(n>0,'Missing class')
        tp=(pp[:,truth==j]==j).sum(1)
        recalls.append(tp/n); f1.append(2*tp/(n+(pp==j).sum(1)))
        check('recall_'+p,recalls[-1])
    check('accuracy',(pp==truth).mean(1));check('balanced_accuracy',np.mean(recalls,0))
    check('min_recall',np.min(recalls,0));check('macro_f1',np.mean(f1,0));check('n_unassigned',(pp==k).sum(1))
    return f,ids,names,truth,pred

def load_fold(root,species,split,path,mode=None,tier=None):
    d=e.Data(root,species,split)
    try: return check_result(d,path,mode,tier)
    finally: d.close()
