"""R34: verified train-only panels from R32. Do not write to the source directory."""
from pathlib import Path
import argparse, json, shutil
import numpy as np
import pandas as pd
import engine,grid,verify
from grid import req
OLD_CODE={'recover.py': '86cc3be6018ba571c4d81c54c973d021e8fe1765779e42c101d65f20eef56016', 'popstats.py': '4c22b18bcad5053cd2c2675d7250229d5366141336e7c7b3a9d41c8f8078feca', 'grid.py': '6e5136d93945bfd0e07ad597d87625efd19a2eeb6f0a60fdceac7664b8d626e1', 'ranking.py': '1cfcf18df8570a5bb5204100f2680e1125bdcd5f92a317a907c95ec396d03352', 'pilot.py': '74a5cb782c5ae39aed650046e8da8de8090253fe5bdd27c789a81b9f2dfc8500', 'outer.py': '4fb1401c3d5c9dd139ee50ca151a2e3ef2696163b35ee442987c9619ce36e4d5', 'preflight.py': '1112400fe53c3b56681913e90cd8b8732074acd9c54a578ad645add149996383', 'tests.py': '7c2ac95788e7219983831f5bd7b89d35bb148a0c4bc85d4edab0066f3d8e47df', 'reference_rank.py': '5c84c560f36495c49e2d1a78b093ef2865333ebf0746b726cefcbe64086a640d', 'verify.py': '48840d2f596efb35b3463f71786859585c562c50552b1a649718c689257728b5', 'report.py': 'ee85b188457c1ccd07ae62a4e43a7ff5ee00f572e5e7ffacdd6acdb7a4452744', 'outer_report.py': '1ec82c1c3cb79c5d0bcf4aeb8ea688c4e255798ae5ae0524d7d477c0ae74b940', 'engine.py': '531727ff35ea204596e2263eda9d76215ce24c2301d69835f7c545c45ce72fd6', 's2_reference.py': '44eaa4c134154f3a5c3893c8c7ccac172d4a5f5a803324c2004737109f9627e1'}
OLD_MODELS=['hwe', 'empirical', 'hwe_shrink', 'lr_l1', 'lr_l2', 'lr_en', 'svm', 'rbf', 'extra', 'rf', 'knn', 'mlp', 'catboost', 'xgboost', 'lightgbm']
OLD_SIZES=[1, 2, 3, 5, 7, 10, 15, 20, 30, 40, 50, 75, 100, 150, 200, 250, 300, 400, 500, 600, 750, 1000, 1500, 2000, 5000]
OLD_MODES=['none', 'global02', 'global03', 'global04', 'global05', 'global08', 'cond02', 'cond03', 'cond04', 'cond05', 'cond08', 'local02', 'physical500kb', 'physical1Mb', 'soft_global', 'soft_cond']

def original(d,part,names):
    path=d.r/'08_validation'/'grid_verified_r32'/d.split/part
    meta=json.loads((path/'parameters.json').read_text())
    sig=dict(grid.signature(d),version='grid_verified_r32',code=OLD_CODE,sizes=OLD_SIZES,ld_modes=OLD_MODES,classifiers=OLD_MODELS)
    sig.pop('ranking_subset')
    # Only the three optional boosters may differ from the source environment.
    sig['versions'].pop('xgboost-cpu',None)
    for k in grid.OPTIONAL:
        sig['versions'][k]=meta['signature']['versions'][k]
    req(grid.check_done(path,sig),f'Invalid R32 result {path}')
    req(set(names)==set(meta['checksums']),f'File list mismatch {path}')
    return path,sig

def prepare(d,rank_only=False):
    target=grid.workdir(d)/'rank'
    sig=grid.signature(d)
    if not grid.check_done(target,sig):
        src,_=original(d,'rank',['candidate_data.npz','rankings.npz','ranking_summary.tsv','score_sample.npz'])
        tmp=grid.begin(target)
        try:
            with np.load(src/'rankings.npz',allow_pickle=False) as z:
                ranks={name+'__'+field:z[name+'__'+field] for name in grid.RANKS for field in ('rows','scores')}
            union=np.unique(np.concatenate([ranks[k+'__rows'] for k in grid.RANKS]))
            grid.validate_rows(d,union)
            np.savez_compressed(tmp/'rankings.npz',**ranks)
            with np.load(src/'candidate_data.npz',allow_pickle=False) as z:
                ix=grid.locate(z['row_index'],union)
                np.savez_compressed(tmp/'candidate_data.npz',row_index=union,**{key:z[key][ix] for key in ('gt','pos','chrom')})
            grid.commit(tmp,target,sig,{'rankings':len(grid.RANKS),'source':str(src),'parameters_sha256':grid.sha(src/'parameters.json')})
        except BaseException: shutil.rmtree(tmp,ignore_errors=True); raise
    if rank_only:return
    target=grid.workdir(d)/'ld'
    if not grid.check_done(target,sig):
        src,_=original(d,'ld',['panels.npz','ld_summary.tsv'])
        tmp=grid.begin(target)
        try:
            with np.load(src/'panels.npz',allow_pickle=False) as z:
                panels={k+'__global05':z[k+'__global05'] for k in grid.RANKS}
            raw=grid.load_rank(d)
            for k in grid.RANKS:
                keep=panels[k+'__global05']
                req(np.array_equal(raw[k][0][np.isin(raw[k][0],keep)],keep),'LD panel out of rank order')
            np.savez_compressed(tmp/'panels.npz',**panels)
            grid.commit(tmp,target,sig,{'source':str(src),'parameters_sha256':grid.sha(src/'parameters.json')})
        except BaseException: shutil.rmtree(tmp,ignore_errors=True); raise

def reuse(d,mode,tier,panels):
    part=Path('grid')/mode/tier
    if not (d.r/'08_validation'/'grid_verified_r32'/d.split/part/'DONE').is_file():
        req(tier=='large',f'Required R32 small cache missing {d.split} {mode}')
        return None
    src,sig=original(d,part,['panels.npz','predictions.npz','metrics.tsv.gz'])
    f,_,_,_,pr=verify.check_result(d,src,mode,tier,expected_legacy=sig)
    with np.load(src/'panels.npz',allow_pickle=False) as z:
        req(all(np.array_equal(z[k],v) for k,v in panels.items()),'Old panel mismatch')
    versions=grid.versions()
    allowed=list(grid.BASE_MODELS)
    for name in grid.OPTIONAL:
        old=sig['versions'].get(name)
        if name=='xgboost': old=old or sig['versions'].get('xgboost-cpu')
        if old is not None and old==(versions.get(name+'-cpu') or versions.get(name)):allowed.append(name)
    keep=(f.classifier.isin(allowed)&f.ranking.isin(grid.RANKS)&f.panel_size.isin(grid.SIZES)&~f.status.eq('dependency_missing')).to_numpy()
    return f.loc[keep].reset_index(drop=True),pr[keep],{'reused_from':str(src),'reused_rows':int(keep.sum()),'source_sha256':grid.sha(src/'parameters.json')}

def run(d,mode,tier,memo=None):
    req(int(d.row.inner_fold)>0,'Not inner CV')
    path=grid.workdir(d)/'grid'/mode/tier
    if not grid.check_done(path,grid.signature(d)):
        prepare(d)
        panels=grid.panel_set(d,mode)
        req(set(panels)==set(grid.RANKS),'Missing ranking')
        old=reuse(d,mode,tier,panels)
        grid.save_eval(d,path,panels,mode,tier=tier,reuse=old,memo=memo)
    f,*_=verify.check_result(d,path,mode,tier)
    print('PASS',d.species,d.split,mode,tier,f.status.value_counts().to_dict(),flush=True)

def smoke(d):
    prepare(d)
    r=grid.panel_set(d,'none')['random']
    req(len(r)>=1000,'Not enough random SNPs for 1000-SNP smoke test')
    allr,g,_,_=grid.candidate_data(d)
    gt=g[grid.locate(allr,r[:1000])]
    for c in grid.CLASSES:
        for s in [5,1000]:
            p=grid.fit_predict(d,gt,c,s)
            req(len(p)==len(d.val) and np.isin(p,np.append(d.names,'UNASSIGNED')).all(),f'Bad prediction {c}')
        print('SMOKE PASS',d.species,c,'5,1000 SNP',flush=True)

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('species',choices=grid.SPECIES);a.add_argument('split')
    a.add_argument('--mode',choices=grid.MODES+['both'],default='both');a.add_argument('--tier',choices=['small','large'],default='small')
    a.add_argument('--smoke',action='store_true')
    x=a.parse_args()
    d=engine.Data(Path.cwd(),x.species,x.split)
    try:
        if x.smoke: smoke(d)
        else:
            memo={}
            for mode in (grid.MODES if x.mode=='both' else [x.mode]):
                run(d,mode,x.tier,memo)
    finally:d.close()
