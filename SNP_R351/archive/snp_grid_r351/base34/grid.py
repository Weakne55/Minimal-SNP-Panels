#!/usr/bin/env python3
"""Immutable, training-only nested-CV grid. Run through launch.sh."""
import argparse, hashlib, importlib, importlib.metadata as md, inspect, json, os, shutil, tempfile, time, warnings, math
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.exceptions import ConvergenceWarning
from sklearn.neighbors import KNeighborsClassifier
from sklearn.neural_network import MLPClassifier
from sklearn.utils.class_weight import compute_sample_weight
import engine as e
from ranking import score, merge, DistanceLookup, hash64

HERE=Path(__file__).resolve().parent
RUN='grid_reuse_r34'
POOL=5000
SIZES=[1,2,3,5,7,10,15,20,30,40,50,75,100,150,200,250,300,400,500,600,750,1000]
MODES=['none','global05']
RANKS=['random', 'max_delta_AF', 'mean_pairwise_delta_AF', 'min_delta_AF', 'rms_delta_AF', 'mean_smoothed_delta_AF', 'af_variance', 'max_one_vs_rest_delta_AF', 'max_ovr_equal', 'private_allele_count', 'private_allele_strength', 'fixed_difference_count', 'nei_gst', 'jost_D', 'weir_cockerham_theta', 'wc_pair_mean', 'wc_pair_min', 'wc_pair_max', 'hudson_fst_pair_mean', 'hudson_fst_pair_min', 'hudson_fst_pair_max', 'hudson_fst_global', 'chi2', 'g_test', 'cramers_v', 'anova_F', 'fisher_score_equal', 'kruskal_wallis', 'rosenberg_In', 'genotype_MI', 'genotype_MI_empirical_prior', 'normalized_genotype_MI', 'nmi_symmetric', 'bayes_single_snp', 'bayes_single_snp_emp', 'bhattacharyya_alleles', 'hellinger_alleles', 'tv_alleles', 'kl_max_alleles', 'jeffreys_alleles', 'js_alleles', 'chernoff_alleles', 'renyi2_max_alleles', 'bhattacharyya_hwe', 'hellinger_hwe', 'tv_hwe', 'kl_max_hwe', 'jeffreys_hwe', 'js_hwe', 'chernoff_hwe', 'renyi2_max_hwe', 'wasserstein_hwe', 'bhattacharyya_emp', 'hellinger_emp', 'tv_emp', 'kl_max_emp', 'jeffreys_emp', 'js_emp', 'chernoff_emp', 'renyi2_max_emp', 'wasserstein_emp']
BASE_MODELS=['hwe','empirical','hwe_shrink','lr_l2','svm','rbf','extra','rf','knn']
CORE=BASE_MODELS+['ridge','gaussian_nb','centroid']
OPTIONAL={'catboost':'catboost','xgboost':'xgboost','lightgbm':'lightgbm'}
CLASSES=CORE+list(OPTIONAL)
KEY=['ranking','ld','classifier','panel_size']
SPECIES=['polar_bear','beluga']

def req(x,m):
    if not x: raise ValueError(m)
def sha(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for b in iter(lambda:f.read(1<<20),b''): h.update(b)
    return h.hexdigest()
def versions():
    out={}
    for p in ['numpy','scipy','pandas','h5py','scikit-learn',*OPTIONAL.values()]:
        try: out[p]=md.version(p)
        except md.PackageNotFoundError: out[p]=None
    try: out['xgboost-cpu']=md.version('xgboost-cpu')
    except md.PackageNotFoundError: out['xgboost-cpu']=None
    return out
def signature(d):
    # Source byte sizes and mtime of HDF5; full mask contents checked in preflight.
    q=d.cache/'genotypes.h5'; st=q.stat()
    return {'version':RUN,'code':{p.name:sha(p) for p in sorted(HERE.glob('*.py'))},'versions':versions(),
            'h5_size':st.st_size,'h5_mtime_ns':st.st_mtime_ns,'samples_sha256':sha(d.cache/'samples.tsv'),
            'splits_sha256':sha(d.cache/'splits.tsv'),'cv_sha256':sha(d.r/'03_cv_splits/cv_splits.tsv') if d.split!='full' else None,
            'species':d.species,'split':d.split,'train_ids':d.samples.sample_id.iloc[d.train].tolist(),
            'eval_ids':d.samples.sample_id.iloc[d.val].tolist(),'pool':POOL,'sizes':SIZES,'classifiers':CLASSES,'ld_modes':MODES,'ranking_subset':RANKS}
def workdir(d): return d.r/'08_validation'/RUN/d.split
def check_done(path,sig):
    if not path.exists(): return False
    req((path/'DONE').is_file() and (path/'DONE').read_text().strip()=='COMPLETE',f'Incomplete committed directory: {path}')
    meta=json.loads((path/'parameters.json').read_text())
    req(meta['signature']==sig,f'Provenance mismatch: {path}')
    for name,digest in meta['checksums'].items():
        req(sha(path/name)==digest,f'Damaged output: {path/name}')
    return True
def begin(path):
    path.parent.mkdir(parents=True,exist_ok=True)
    return Path(tempfile.mkdtemp(prefix=path.name+'.partial.',dir=path.parent))
def commit(tmp,path,sig,extra):
    fs={p.name:sha(p) for p in tmp.iterdir() if p.is_file()}
    (tmp/'parameters.json').write_text(json.dumps({'signature':sig,'checksums':fs,**extra},indent=2)+'\n')
    (tmp/'DONE').write_text('COMPLETE\n')
    tmp.rename(path)
def validate_rows(d,rows):
    req(len(rows)==len(np.unique(rows)),'Duplicate rows')
    m=d.take('s2_mask',rows)[:,d.idx//8]
    req(np.all((m>>(d.idx%8))&1),'Non-S2 rows')
def load_rank(d):
    path=workdir(d)/'rank'
    req(check_done(path,signature(d)),'No valid ranks')
    with np.load(path/'rankings.npz',allow_pickle=False) as z:
        return {k[:-6]:(z[k],z[k[:-6]+'__scores']) for k in z.files if k.endswith('__rows')}
def rank(d):
    path=workdir(d)/'rank'; sig=signature(d)
    if check_done(path,sig): print('SKIP',path,flush=True); return
    tmp=begin(path); start=time.time()
    try:
        sizes=np.array([(d.y==p).sum() for p in d.names])
        lookup=DistanceLookup(sizes,90,.5,lookup_mib=8192)
        top={}; valid={}; inf={}; sample=None; seen=0
        for rows,c in d.blocks():
            calls=c.sum(2); n=calls.sum(1); ac=(c[:,:,1]+2*c[:,:,2]).sum(1)
            req(np.all(calls*100>=90*sizes) and np.all(n*100>=95*len(d.train)) and np.all(np.minimum(ac,2*n-ac)>=1),'S2 rule violation')
            total_scores=score(c,rows,lookup)
            sc={k:total_scores[k] for k in RANKS}
            for k,v in sc.items():
                valid[k]=valid.get(k,0)+int((~np.isnan(v)).sum())
                inf[k]=inf.get(k,0)+int(np.isinf(v).sum())
                top[k]=merge(top.get(k),rows,v,POOL)
            # Uniform deterministic sample of eligible loci, same loci across methods.
            mat=np.column_stack(list(sc.values())); keys=hash64(rows,2026)
            if sample is not None:
                rows=np.r_[sample[0],rows]; keys=np.r_[sample[1],keys]; mat=np.vstack([sample[2],mat])
            take=np.argpartition(keys,min(len(keys),10000)-1)[:min(len(keys),10000)]
            sample=(rows[take],keys[take],mat[take]); seen+=len(c)
        req(seen==int(d.row.n_S2),'Unexpected S2 count')
        for k,(rows,v) in top.items():
            req(len(rows)==len(np.unique(rows)),'Duplicate top rows'); req(not np.isnan(v).any() and np.all(v[:-1]>=v[1:]),'Ranking ordering')
        np.savez_compressed(tmp/'rankings.npz',**{k+'__rows':r for k,(r,v) in top.items()},**{k+'__scores':v for k,(r,v) in top.items()})
        # Materialize the union only after ranking is finished. LD reads train columns only.
        union=np.unique(np.concatenate([v[0] for v in top.values()])); validate_rows(d,union)
        np.savez_compressed(tmp/'candidate_data.npz',row_index=union,gt=d.take('gt',union),chrom=d.take('chrom_code',union),pos=d.take('pos',union))
        order=np.argsort(sample[0]); np.savez_compressed(tmp/'score_sample.npz',row_index=sample[0][order],methods=np.array(list(sc)),scores=sample[2][order])
        pd.DataFrame([{'ranking':k,'eligible_loci':seen,'defined_scores':valid[k],'infinite_scores':inf[k],'top_count':len(top[k][0])} for k in top]).to_csv(tmp/'ranking_summary.tsv',sep='\t',index=False)
        commit(tmp,path,sig,{'elapsed_seconds':time.time()-start,'rankings':len(top),'n_S2':seen})
        print('RANK DONE',d.species,d.split,len(top),time.time()-start,flush=True)
    except BaseException: shutil.rmtree(tmp,ignore_errors=True); raise

def subset(d,rows,score,mode,g,chrom,pos,R=None):
    if mode=='none': return rows
    if not len(rows): return rows
    if mode.startswith('physical'): ix=e.greedy_filter(None,chrom,pos,physical=500000 if mode=='physical500kb' else 1000000)
    else:
        if R is None: R=e.corr2(g,mode.startswith('cond') or mode=='soft_cond',d.y)
        if mode.startswith('soft'):
            # positive rank-percentile utility, not arbitrary score units/signs. Max r² penalty.
            utility=(len(rows)-np.arange(len(rows)))/len(rows)
            ix=e.soft_filter(R,utility,500)
        elif mode=='local02': ix=e.greedy_filter(R,chrom,pos,.2,window=1000000)
        else: ix=e.greedy_filter(R,chrom,pos,int(mode[-2:])/10)
        if not mode.startswith('soft') and len(ix)>1:
            # independent sanity check on retained r², within window if requested.
            limit=.2 if mode=='local02' else int(mode[-2:])/10
            for start in range(0,len(ix),128):
                ids=ix[start:start+128]
                block=R[np.ix_(ids,ix)]
                invalid=(~np.isfinite(block))|(block>limit+2e-12)
                if mode=='local02':
                    invalid &= (chrom[ids,None]==chrom[ix])&(np.abs(pos[ids,None].astype('int64')-pos[ix])<=1000000)
                invalid[np.arange(len(ids)),start+np.arange(len(ids))]=False
                req(not invalid.any(),'Retained LD violates cutoff')
    if mode.startswith('physical') and len(ix)>1:
        for ch in np.unique(chrom[ix]):
            gaps=np.diff(np.sort(pos[ix[chrom[ix]==ch]].astype(np.int64)))
            req(np.all(gaps>(500000 if mode=='physical500kb' else 1000000)),'Spacing violation')
    return rows[ix]

def prepare_ld(d):
    path=workdir(d)/'ld'; sig=signature(d)
    if check_done(path,sig): print('SKIP',path,flush=True); return
    ranks=load_rank(d); tmp=begin(path); start=time.time()
    try:
        allr,g,c,p=candidate_data(d); g=g[:,d.train]
        panels={}; memo={}
        for name,(rows,sc) in ranks.items():
            key=rows.tobytes()
            if key not in memo:
                ix=locate(allr,rows); gg,cc,pp=g[ix],c[ix],p[ix]
                out={}
                for mode in (m for m in MODES if m.startswith('physical')):
                    out[mode]=subset(d,rows,sc,mode,gg,cc,pp)
                for cond in (False,):
                    R=e.corr2(gg,cond,d.y) if len(rows) else None
                    for mode in MODES:
                        if (not cond and (mode.startswith('global') or mode=='local02' or mode=='soft_global')) or (cond and (mode.startswith('cond') or mode=='soft_cond')):
                            out[mode]=subset(d,rows,sc,mode,gg,cc,pp,R)
                    del R
                memo[key]=out
            for mode,r in memo[key].items(): panels[name+'__'+mode]=r
            print('LD',d.species,d.split,name,flush=True)
        np.savez_compressed(tmp/'panels.npz',**panels)
        pd.DataFrame([{'panel':k,'available_snps':len(v)} for k,v in panels.items()]).to_csv(tmp/'ld_summary.tsv',sep='\t',index=False)
        commit(tmp,path,sig,{'elapsed_seconds':time.time()-start})
    except BaseException: shutil.rmtree(tmp,ignore_errors=True); raise

def candidate_data(d):
    path=workdir(d)/'rank'; req(check_done(path,signature(d)),'Candidate cache incomplete')
    with np.load(path/'candidate_data.npz',allow_pickle=False) as z:
        r,g,c,p=(z[k] for k in ['row_index','gt','chrom','pos'])
    req(len(r)==len(g)==len(c)==len(p) and np.all(r[1:]>r[:-1]) and g.shape[1]==len(d.samples),'Candidate cache layout')
    return r,g,c,p
def locate(allr,rows):
    ix=np.searchsorted(allr,rows); req(np.all(ix<len(allr)) and np.array_equal(allr[ix],rows),'Panel outside verified rank union'); return ix

def panel_set(d,mode):
    if mode=='none': return {k:v[0] for k,v in load_rank(d).items()}
    p=workdir(d)/'ld'; req(check_done(p,signature(d)),'LD panels missing')
    with np.load(p/'panels.npz',allow_pickle=False) as z:
        return {k.rsplit('__',1)[0]:z[k] for k in z.files if k.endswith('__'+mode)}

def supported(c):
    if c not in OPTIONAL: return True
    try: importlib.import_module(OPTIONAL[c]); return True
    except ImportError as ex: raise RuntimeError(f'Required module {c} unavailable') from ex
def fit_predict(d,g,c,s):
    req(c in CLASSES,'Classifier outside R34 grid')
    tr=g[:s,d.train]; te=g[:s,d.val]
    if c in ('hwe','empirical','hwe_shrink'): return e.predict(d,g,c,s)
    X,Z,_=e.impute(tr,te); y=np.searchsorted(d.names,d.y); k=len(d.names)
    weights=compute_sample_weight('balanced',y)
    fit={}
    if c=='ridge':
        from sklearn.linear_model import RidgeClassifier
        m=RidgeClassifier(alpha=1.,class_weight='balanced',solver='cholesky')
    elif c=='gaussian_nb':
        from sklearn.naive_bayes import GaussianNB
        m=GaussianNB(priors=np.ones(k)/k,var_smoothing=1e-8)
    elif c=='centroid':
        means=np.stack([X[y==i].astype(np.float64).mean(axis=0) for i in range(k)])
        dist=((Z[:,None,:]-means[None,:,:])**2).sum(axis=2)
        pred=d.names[dist.argmin(axis=1)].astype(object)
        pred[(te>=0).sum(axis=0)==0]='UNASSIGNED'
        return pred
    elif c=='knn': m=KNeighborsClassifier(n_neighbors=min(3,len(X)),weights='uniform')
    elif c=='catboost':
        from catboost import CatBoostClassifier
        m=CatBoostClassifier(iterations=100,depth=4,learning_rate=.1,loss_function='MultiClass',thread_count=1,random_seed=42,verbose=False,allow_writing_files=False)
        fit['sample_weight']=weights
    elif c=='xgboost':
        from xgboost import XGBClassifier
        m=XGBClassifier(n_estimators=100,max_depth=3,learning_rate=.1,n_jobs=1,random_state=42,tree_method='hist',eval_metric='mlogloss')
        fit['sample_weight']=weights
    elif c=='lightgbm':
        from lightgbm import LGBMClassifier
        m=LGBMClassifier(n_estimators=100,max_depth=3,num_leaves=7,min_child_samples=3,n_jobs=1,random_state=42,verbosity=-1)
        fit['sample_weight']=weights
    else:
        m=e.model(c)
    m.fit(X,y,**fit)
    yp=np.asarray(m.predict(Z)).reshape(-1).astype(int); req(np.all((yp>=0)&(yp<k)),'Invalid predicted class')
    pred=d.names[yp].astype(object); pred[(te>=0).sum(0)==0]='UNASSIGNED'
    return pred

def likelihood_curve(d,g,c,sizes):
    g=g[:max(sizes)]; tr=g[:,d.train]; te=g[:,d.val]; k=len(d.names); ll=[]
    total=2*(tr>=0).sum(1); pooled=(np.maximum(tr,0).sum(1)+.5)/(total+1)
    for cls in d.names:
        x=tr[:,d.y==cls]; ct=np.stack([(x==v).sum(1) for v in range(3)],1)
        n=ct.sum(1); ac=ct[:,1]+2*ct[:,2]
        if c=='empirical': pr=(ct+.5)/(n[:,None]+1.5)
        else:
            p=(ac+.5+10*pooled)/(2*n+11) if c=='hwe_shrink' else (ac+.5)/(2*n+1)
            pr=e.hwe(p)
        ll.append(np.where(te>=0,np.take_along_axis(np.log(pr),np.maximum(te,0),axis=1),0))
    cs=np.cumsum(np.stack(ll,axis=2),axis=0); calls=np.cumsum(te>=0,axis=0)
    for s in sizes:
        v=cs[s-1]; pred=d.names[v.argmax(1)].astype(object)
        pred[(calls[s-1]==0)|(np.isclose(v,v.max(1,keepdims=True),rtol=0,atol=1e-10).sum(1)!=1)]='UNASSIGNED'
        yield s,pred

def fast_metrics(truth,pred,names):
    k=len(names); ti=np.searchsorted(names,truth)
    pi=np.full(len(pred),k,int)
    ok=pred!='UNASSIGNED'; pi[ok]=np.searchsorted(names,pred[ok])
    req(np.all(pi[ok]<k) and np.all(ti<k) and np.array_equal(names[pi[ok]],pred[ok]) and np.array_equal(names[ti],truth),'Invalid class code')
    req(np.all(np.bincount(ti,minlength=k)>0),'Missing evaluation class')
    cm=np.bincount(ti*(k+1)+pi,minlength=k*(k+1)).reshape(k,k+1)
    n=cm.sum(1); tp=cm[np.arange(k),np.arange(k)]; pc=cm[:,:k].sum(0)
    recall=tp/n
    return {'accuracy':float(tp.sum()/n.sum()),'balanced_accuracy':float(recall.mean()),
            'min_recall':float(recall.min()),'macro_f1':float(np.mean(2*tp/(n+pc))),
            'n_unassigned':int(cm[:,k].sum()),**{'recall_'+p:float(v) for p,v in zip(names,recall)}}

def evaluate(d,panels,mode,configs=None,pilot=False,tier='all',memo=None):
    nr=[]; preds=[]; truth=d.pops[d.val]; codes={p:i for i,p in enumerate(d.names)}; codes['UNASSIGNED']=len(codes)
    allr,allgt,_,_=candidate_data(d); memo={} if memo is None else memo; avail={c:supported(c) for c in CLASSES}
    for name,rows in panels.items():
        g=allgt[locate(allr,rows)]; req(len(rows)==len(np.unique(rows)),'Duplicate panel SNP')
        # In a valid S2 locus all animals may be heterozygous. CatBoost rejects all-constant panels.
        tr=g[:,d.train]
        lo=np.where(tr>=0,tr,3).min(1)
        hi=tr.max(1)
        variable=np.maximum.accumulate(hi>lo)
        for c in CLASSES:
            sizes=[s for s in SIZES if (configs is None or (name,c,s) in configs)]
            if pilot: sizes=[s for s in sizes if s in [1,7,100]]
            elif tier=='small': sizes=[s for s in sizes if s<=100]
            elif tier=='large': sizes=[s for s in sizes if s>100]
            if not sizes: continue
            feasible=[s for s in sizes if s<=len(rows)]
            if c in ['hwe','empirical','hwe_shrink'] and feasible:
                lp=dict(likelihood_curve(d,g,c,feasible))
            else: lp={}
            for s in sizes:
                rec={'species':d.species,'split':d.split,'ranking':name,'ld':mode,'classifier':c,'panel_size':s,'available_snps':len(rows),'status':'ok','fit_seconds':0.,'warning':''}
                if s>len(rows): rec['status']='insufficient_candidates'
                elif not avail[c]: rec['status']='dependency_missing'
                elif c in ('catboost','gaussian_nb') and not variable[s-1]: rec['status']='constant_features'
                elif s in lp: pred=lp[s]
                else:
                    key=(c,hashlib.blake2b(rows[:s].tobytes(),digest_size=16).digest())
                    cached=key in memo
                    if not cached:
                        t=time.time()
                        with warnings.catch_warnings(record=True) as w:
                            warnings.simplefilter('always',ConvergenceWarning)
                            try:
                                pred=fit_predict(d,g,c,s)
                            except Exception:
                                print('FATAL FIT',d.species,d.split,mode,name,c,s,flush=True)
                                raise
                        warn=[str(x.message) for x in w if issubclass(x.category,ConvergenceWarning)]
                        memo[key]=(pred,time.time()-t,'; '.join(warn))
                    pred,secs,warn=memo[key]; rec['fit_seconds']=0. if cached else secs; rec['cached']=cached; rec['warning']=warn
                    if warn: rec['status']='nonconverged'
                if rec['status'] in ['ok','nonconverged']:
                    rec.update(fast_metrics(truth,pred,d.names))
                    rec['mean_test_call_rate']=float((g[:s,d.val]>=0).mean())
                    pc=np.array([codes[x] for x in pred],np.uint8)
                    req(np.isclose(rec['balanced_accuracy'],np.mean([rec['recall_'+p] for p in d.names])),'BA inconsistency')
                else: pc=np.full(len(truth),255,np.uint8)
                preds.append(pc); nr.append(rec)
        print('GRID',d.species,d.split,mode,name,flush=True)
    f=pd.DataFrame(nr)
    if 'balanced_accuracy' not in f:
        for field in ['accuracy','balanced_accuracy','min_recall','macro_f1','n_unassigned','mean_test_call_rate']+['recall_'+p for p in d.names]: f[field]=np.nan
    req(not f.duplicated(KEY).any(),'Duplicate grid keys')
    return f,np.stack(preds) if preds else np.empty((0,len(truth)),np.uint8)
def save_eval(d,path,panels,mode,configs=None,pilot=False,tier='all',reuse=None,memo=None):
    sig=signature(d)
    if check_done(path,sig): print('SKIP',path,flush=True); return
    tmp=begin(path); start=time.time()
    try:
        extra={}
        if reuse is None:
            f,pred=evaluate(d,panels,mode,configs,pilot,tier,memo)
        else:
            req(not pilot and configs is None and tier in ('small','large'),'Invalid reuse scope')
            prev,pr,extra=reuse
            req(set(BASE_MODELS)<=set(prev.classifier) and len(prev)==len(pr),'Bad source roster')
            sizes=[s for s in SIZES if (s<=100)==(tier=='small')]
            remaining={(name,c,s) for name in panels for c in CLASSES for s in sizes}
            for row in prev.itertuples():
                remaining.remove((row.ranking,row.classifier,row.panel_size))
            req(not any(c in BASE_MODELS for _,c,_ in remaining),'Missing old base rows')
            prev['origin']='R32'
            if remaining:
                fresh,fp=evaluate(d,panels,mode,remaining,tier=tier,memo=memo)
                fresh['origin']='R34'
                f=pd.concat([prev,fresh],ignore_index=True)
                pred=np.concatenate([pr,fp],axis=0)
            else:
                f,pred=prev,pr; fresh=[]
            req(not f.duplicated(KEY).any() and len(f)==len(CLASSES)*len(sizes)*len(panels),'Bad joined grid')
            print('IMPORTED',len(prev),'NEW',len(fresh),flush=True)
        if 'origin' not in f:f['origin']='R34'
        req(not (f.status=='dependency_missing').any(),'Boosting dependency unavailable')
        f.to_csv(tmp/'metrics.tsv.gz',sep='\t',index=False,compression='gzip')
        np.savez_compressed(tmp/'predictions.npz',predictions=pred,eval_ids=d.samples.sample_id.iloc[d.val].to_numpy(dtype=str),truth=np.searchsorted(d.names,d.pops[d.val]).astype(np.uint8),classes=d.names,ranking=f.ranking.to_numpy(dtype=str),ld=f.ld.to_numpy(dtype=str),classifier=f.classifier.to_numpy(dtype=str),panel_size=f.panel_size.to_numpy(int))
        np.savez_compressed(tmp/'panels.npz',**panels)
        commit(tmp,path,sig,{'elapsed_seconds':time.time()-start,'status_counts':f.status.value_counts().to_dict(),**extra})
    except BaseException: shutil.rmtree(tmp,ignore_errors=True); raise

def inner(d,mode,pilot=False,tier='all',memo=None):
    req(int(d.row.inner_fold)>0,'Not inner fold')
    panels=panel_set(d,mode)
    if pilot: panels={k:v for k,v in panels.items() if k in ['random','max_delta_AF','bhattacharyya_hwe']}
    save_eval(d,workdir(d)/('pilot' if pilot else 'grid')/mode/('pilot' if pilot else tier),panels,mode,pilot=pilot,tier=tier)


def main():
    p=argparse.ArgumentParser(); p.add_argument('action',choices=['rank','ld','grid','pilot']); p.add_argument('--root',type=Path,default=Path.cwd()); p.add_argument('--species',choices=SPECIES,required=True); p.add_argument('--split',required=True); p.add_argument('--mode',choices=MODES,default='none'); p.add_argument('--tier',choices=['small','large'],default='small'); a=p.parse_args()
    d=e.Data(a.root,a.species,a.split)
    try:
        req(int(d.row.inner_fold)>0,'This calculation is inner CV only')
        if a.action=='rank': rank(d)
        elif a.action=='ld': prepare_ld(d)
        elif a.action=='grid': inner(d,a.mode,tier=a.tier)
        else: rank(d); prepare_ld(d); [inner(d,m,True) for m in ['none','global02','cond02']]
    finally: d.close()
if __name__=='__main__': main()
