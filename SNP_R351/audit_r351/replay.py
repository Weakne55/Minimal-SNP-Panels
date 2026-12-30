"""Read genotype data from sphinx. Only write a new audit directory."""
import sys, json, os, tempfile, platform
from pathlib import Path
import numpy as np
import pandas as pd
from importlib.metadata import version,PackageNotFoundError
home=Path.cwd()
sys.path.insert(0,str(home))
from src.config import MODELS, RANKS, grid_keys,require
from src.classifiers import predict,impute
from src.classifiers.models import make_model
from src.ranking import score_all
from src.panels import panel_conflicts
sys.path.insert(0,str(home/'archive/snp_grid_r351/base34'))
from engine import Data

def read(p):
    return pd.read_csv(p,sep='\t',keep_default_na=False)

def replay(sp,split,tests,folder):
    base=home/'results'/sp/('outer' if split.endswith('i00') else 'inner')
    d=Data(home.parent,sp,split)
    try:
        # Cached genotypes used for this split. HDF5 sample order checked in Data.
        cached=home.parent/'results'/sp/'08_validation/grid_complete_r35'/split/'prepared/inputs.npz'
        with np.load(cached,allow_pickle=False) as z:
            ids=z['rows']; mat=z['gt']
        assert len(np.unique(ids))==len(ids) and mat.shape==(len(ids),len(d.samples))
        row=pd.Series(np.arange(len(ids)),index=ids)
        raw=read(base/'rankings'/(split+'.tsv.gz'))
        ld=read(base/'panels'/(split+'.tsv.gz'))
        selected={'none':raw,'global05':ld}
        names=d.samples.sample_id.to_numpy(str)
        def X(positions,ix):
            return pd.DataFrame(mat[row.loc[positions].values][:,ix].T,index=names[ix],columns=positions)
        y=pd.Series(d.y,index=names[d.train])
        # Every method at ranks 1, 2, 10, 40, 100, 500, 1000. No new whole-genome scan.
        ranks=[1,2,10,40,100,500,1000]
        scores=read(base/'scores'/(split+'.tsv.gz'))
        sample=scores[scores['rank'].isin(ranks)]
        loci=np.unique(sample.row_index)
        assert np.array_equal(mat[row.loc[loci].values],d.take('gt',loci))
        scores2=score_all(X(loci,d.train),y)
        # Compare tied positions under two theoretically equivalent definitions.
        union=np.union1d(raw.af_variance.values[:40],raw.rms_delta_AF.values[:40])
        ref=score_all(X(union,d.train),y)
        check=ref[['af_variance','rms_delta_AF']].copy()
        k=len(d.names)
        check['rms_squared_rescaled']=check.rms_delta_AF**2*(k-1)/(2*k)
        check['abs_diff']=(check.rms_squared_rescaled-check.af_variance).abs()
        for col in ('af_variance','rms_delta_AF'):
            check['rank_'+col]=raw.reset_index().set_index(col)['index'].reindex(union).values+1
        check.to_csv(folder/'equivalence.tsv',sep='\t',float_format='%.17g')
        stats=[]
        for r in RANKS:
            t=sample[sample.ranking==r].sort_values('rank')
            assert t['rank'].tolist()==ranks
            assert np.array_equal(t.row_index,raw[r].iloc[np.array(ranks)-1])
            v=scores2.loc[t.row_index,r].values
            diff=~np.isclose(v,t.score.values,rtol=1e-12,atol=1e-12)
            g=mat[row.loc[ld[r].to_numpy()].values][:,d.train]
            conflicts=np.triu(panel_conflicts(g,g),1).sum()
            stats.append([r,len(v),diff.sum(),conflicts])
        stats=pd.DataFrame(stats,columns='ranking checked different conflicting_LD_pairs'.split())
        stats.to_csv(folder/'scores.tsv',sep='\t',index=False)
        with np.load(base/'predictions'/(split+'.npz'),allow_pickle=False) as z:
            keys=grid_keys()
            for k in keys:np.testing.assert_array_equal(keys[k],z[k])
            np.testing.assert_array_equal(names[d.val],z['eval_ids'])
            np.testing.assert_array_equal(z['classes'],d.names)
            np.testing.assert_array_equal(z['classes'][z['truth']],d.pops[d.val])
            P=z['predictions']
        rows=[]
        for rank,mode,c,n in tests:
            cols=selected[mode][rank].values[:n]
            ref=keys.index[(keys.ranking==rank)&(keys.ld==mode)&(keys.classifier==c)&(keys.panel_size==n)]
            assert len(ref)==1
            prev=np.append(d.names,'UNASSIGNED')[P[ref[0]]]
            assert np.array_equal(mat[row.loc[cols].values],d.take('gt',cols))
            for order,ix in [('used',cols),('canonical',np.sort(cols))]:
                x,t=X(ix,d.train),X(ix,d.val)
                new=predict(c,x,y,t).values
                near=changed_near=0
                if c in ('knn','lr_l2'):
                    A,B=impute(x.values.T,t.values.T)
                    model=make_model(c,len(d.names),len(y)).fit(A,np.searchsorted(d.names,d.y))
                    if c=='knn':
                        dist=np.sort(((B[:,None,:].astype(float)-A[None,:,:])**2).sum(2),axis=1)
                        tie=np.isclose(dist[:,2],dist[:,3],rtol=0,atol=1e-10)
                    else:
                        logits=np.sort(model.decision_function(B),axis=1)
                        tie=logits[:,-1]-logits[:,-2]<=1e-7
                    near=int(tie.sum());changed_near=int((tie&(prev!=new)).sum())
                rows.append([rank,mode,c,n,order,len(new),int((prev!=new).sum()),near,changed_near])
        check=pd.DataFrame(rows,columns='ranking ld classifier size order n changed near_tie changed_near_tie'.split())
        check.to_csv(folder/'replay.tsv',sep='\t',index=False)
        print(sp,split,'scores/LD',stats.iloc[:,1:].sum().to_dict(),'predictions',check.groupby('order').changed.sum().to_dict(),flush=True)
    finally:
        d.close()

def main():
    os.umask(0o077)
    require(sys.flags.optimize==0,'Do not use python -O')
    out=Path(tempfile.mkdtemp(prefix='audit_replay_',dir=home))
    print('OUTPUT',out,flush=True)
    versions={'python':platform.python_version()}
    for pkg in ['scikit-learn','numpy','scipy','pandas','h5py','catboost','lightgbm','xgboost-cpu','xgboost']:
        try:versions[pkg]=version(pkg)
        except PackageNotFoundError:pass
    (out/'versions.json').write_text(json.dumps(versions,indent=2))
    conf=read(Path(__file__).with_name('conflicts.tsv'))
    jobs={}
    for t in conf.itertuples():
        jobs.setdefault((t.species,t.split),[]).append((t.ranking,t.ld,t.classifier,t.size))
    jobs['beluga','r01_o01_i01']=[(r,'none','hwe_shrink',40) for r in ('rms_delta_AF','af_variance')]
    jobs['beluga','r03_o01_i00']=[(r,'none','knn',n) for r in ('mean_pairwise_delta_AF','jost_D') for n in (5,7)]
    for sp,r,n in [('beluga','js_hwe',40),('polar_bear','renyi2_max_alleles',30)]:
        jobs[sp,'r01_o01_i00']=[(r,'global05',m,n) for m in MODELS]
    for (sp,s),experiments in jobs.items():
        folder=out/(sp+'_'+s);folder.mkdir()
        replay(sp,s,experiments,folder)
    print('FINISHED — inspect scores.tsv and replay.tsv, including nonzero differences')
if __name__=='__main__':main()
