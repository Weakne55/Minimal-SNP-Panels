"""R3.5. Read-only R3.4, staged panel extension and exact prediction reuse."""
from pathlib import Path
import argparse, os, sys, json, itertools, hashlib, tempfile, shutil, warnings, time, fcntl
from contextlib import contextmanager
import numpy as np
import pandas as pd
from sklearn.exceptions import ConvergenceWarning
from sklearn.svm import LinearSVC
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'base34'))
import grid as g, engine, verify, outer, extend
from grid import req
RUN='grid_complete_r35'
ROOT=Path.cwd()
R,C,S,L=g.RANKS,g.CLASSES,g.SIZES,g.MODES
MAX=max(S)
KEY=g.KEY
def configs():
    return [(r,l,c,n) for l in L for r in R for c in C for n in S]
def folder(d): return d.r/'08_validation'/RUN/d.split
def tag(r,l): return r+'__'+l
def digest(obj):return hashlib.sha256(json.dumps(obj,sort_keys=True).encode()).hexdigest()
def signature(d):
    return dict(base=g.signature(d),run=RUN,code={k:g.sha(HERE/k) for k in ['pipeline.py','summary.py']})
def readnp(path):
    with np.load(path,allow_pickle=False) as z:return dict(z)
def ts(df,p): df.to_csv(p,sep='\t',index=False)
def read(p):return pd.read_csv(p,sep='\t')
@contextmanager
def lock(p):
    p.parent.mkdir(parents=True,exist_ok=True)
    with open(p,'a') as stream:
        fcntl.flock(stream,fcntl.LOCK_EX)
        yield
@contextmanager
def stage(path,sig):
    tmp=g.begin(path)
    try:
        yield tmp
        g.commit(tmp,path,sig,{})
    except BaseException:
        shutil.rmtree(tmp,ignore_errors=True)
        raise
def split_info(sp):
    a=read(ROOT/'results'/sp/'02_genotypes/s2/splits.tsv')
    f=a[a.split!='full'].sort_values(['repeat','outer_fold','inner_fold'])
    req(a.split.is_unique and len(a)==81 and list(zip(f['repeat'],f.outer_fold,f.inner_fold))==list(itertools.product(range(1,6),range(1,5),range(4))),f'Invalid splits {sp}')
    return f
def manifest():
    tables={sp:split_info(sp) for sp in g.SPECIES}
    # Start the heavier outer folds first and distribute I/O between species.
    return [(sp,v.split,'inner' if v.inner_fold else 'outer') for is_outer in [True,False]
            for pair in zip(*(df[df.inner_fold.eq(0)==is_outer].itertuples() for df in tables.values()))
            for sp,v in zip(g.SPECIES,pair)]
def check_source(d):
    old=g.workdir(d)
    files=['rank']+(['ld']+['grid/'+m+'/'+t for m in L for t in ('small','large')] if d.row.inner_fold else ['outer'])
    sig=g.signature(d)
    for f in files:
        p=old/f
        req((p/'DONE').read_text().strip()=='COMPLETE','Missing DONE '+str(p))
        oldsig=json.loads((p/'parameters.json').read_text())['signature']
        changed=[k for k in sorted(set(oldsig)|set(sig)) if oldsig.get(k)!=sig.get(k)]
        req(oldsig==sig,f'Incompatible R34 source {p}, changed fields {changed}')
    return {f:g.sha(old/f/'parameters.json') for f in files}

def panel_conflicts(x,y):
    # R34 dosage Pearson r², pairwise deletion on training animals only.
    a=(x>=0).astype(float); b=(y>=0).astype(float)
    u=x*a; v=y*b
    n=a@b.T; sx=u@b.T; sy=a@v.T
    vx=(u*u)@b.T-engine.div(sx*sx,n); vy=a@(v*v).T-engine.div(sy*sy,n)
    cov=u@v.T-engine.div(sx*sy,n)
    ok=(n>=max(3,np.ceil(.8*x.shape[1])))&(vx>1e-6)&(vy>1e-6)
    r2=np.zeros_like(n)
    np.divide(cov*cov,vx*vy,out=r2,where=ok)
    return (~ok)|(r2>.5+1e-12)

def append_ld(accepted,train,order,target):
    """Indices in train. Blocked exact greedy filter, no pool x pool allocation."""
    keep=list(accepted)
    for start in range(0,len(order),1024):
        if len(keep)>=target:break
        ids=order[start:start+1024]
        for k in range(0,len(keep),128):
            if not len(ids):break
            ids=ids[~panel_conflicts(train[ids],train[keep[k:k+128]]).any(axis=1)]
        for j in range(0,len(ids),128):
            if len(keep)>=target:break
            ix=ids[j:j+128]
            if j:
                # Newly accepted rows from earlier sub-blocks also constrain this block.
                ix=ix[~panel_conflicts(train[ix],train[keep[origin:]]).any(axis=1)]
            else:origin=len(keep)
            if not len(ix):continue
            bad=panel_conflicts(train[ix],train[ix])
            live=np.ones(len(ix),bool)
            for k,v in enumerate(ix):
                if live[k]:
                    keep.append(int(v))
                    if len(keep)>=target:break
                    live[k:] &= ~bad[k,k:]
    return np.asarray(keep,dtype=np.int64)

def ranked(rows,values,count):
    # Same total ordering as ranking.merge, including ties and infinity.
    ids=np.flatnonzero(~np.isnan(values))
    if len(ids)>count:
        v=values[ids]; cut=np.partition(v,len(ids)-count)[len(ids)-count]
        above=ids[v>cut]; tied=ids[v==cut]; take=count-len(above)
        if take<len(tied):
            tied=tied[np.argpartition(g.hash64(rows[tied],42),take-1)[:take]]
        ids=np.r_[above,tied]
    return ids[np.lexsort((g.hash64(rows[ids],42),-values[ids]))]

def verify_prefix(rows,values,rr,v,ix,method):
    """R34 is authoritative for the first K positions. Check both identity and scores."""
    K=len(rr)
    req(len(v)==K and K>0 and len(ix)>=K,f'{method}: missing ranking entries')
    req(len(np.unique(rr))==K and np.all(v[:-1]>=v[1:]),f'{method}: invalid R34 prefix')
    pos=np.searchsorted(rows,rr)
    req(np.all(pos<len(rows)) and np.array_equal(rows[pos],rr),f'{method}: R34 SNP outside current S2')
    observed=values[pos]
    fresh=ix[:K]
    expected_order=values[fresh]
    changes=np.flatnonzero(fresh!=pos)
    added=np.setdiff1d(fresh,pos,assume_unique=True)
    dropped=np.setdiff1d(pos,fresh,assume_unique=True)
    def close(x,y):return np.isclose(x,y,rtol=1e-12,atol=1e-12,equal_nan=False)
    id_ok=close(observed,v);rank_ok=close(expected_order,v)
    boundary_ok=bool(np.all(close(values[added],v[-1])) and np.all(close(values[dropped],v[-1])))
    finite=np.isfinite(observed)&np.isfinite(v)
    delta=float(np.max(np.abs(observed[finite]-v[finite]))) if finite.any() else 0.
    result=dict(ranking=method,prefix_size=K,changed_positions=len(changes),
                boundary_exchanges=len(added),max_abs_delta_same_snp=delta,
                bad_snp_scores=int((~id_ok).sum()),bad_rank_scores=int((~rank_ok).sum()),
                boundary_ok=boundary_ok,first_change=int(changes[0])+1 if len(changes) else 0)
    if len(changes) or not (id_ok.all() and rank_ok.all() and boundary_ok):
        print('PREFIX_AUDIT',json.dumps(result,sort_keys=True),flush=True)
    if not (id_ok.all() and rank_ok.all() and boundary_ok):
        at=np.flatnonzero(~id_ok|~rank_ok)
        i=int(at[0]) if len(at) else K-1
        raise ValueError(f'R34 score conflict {method} rank={i+1} old_id={rr[i]} '
                         f'old_score={v[i]:.17g} same_id_now={observed[i]:.17g} '
                         f'new_id={rows[fresh[i]]} new_score={expected_order[i]:.17g} '
                         f'boundary_ok={boundary_ok}')
    return pos,result

def tail_batches(rows,values,rr,v,method,audit):
    """Keep R34 prefix locked, consume each remaining defined SNP once in rank order."""
    total=len(rows);K=len(rr);take=min(total,max(4*K,20000))
    ix=ranked(rows,values,take)
    locked,record=verify_prefix(rows,values,rr,v,ix,method)
    audit.append(record)
    # Filtering by row ID is required even if exchange across K occurs.
    start=0
    while True:
        rest=ix[~np.isin(ix,locked,assume_unique=True)]
        if len(rest)>start:
            yield rest[start:],take
        if take>=total or len(ix)<take:return
        start=len(rest)
        take=min(total,take*4)
        ix=ranked(rows,values,take)

def stream_tail(d,names,ranks,panels,work,audit):
    """One training-only S2 scan per split requiring markers beyond the R34 cache."""
    total=int(d.row.n_S2); ns=len(d.samples)
    need=total*(8*len(names)+ns+8)
    req(shutil.disk_usage(work).free>need+128*1024**2,f'Need {need/2**30:.2f} GiB of local scratch + reserve at {work}')
    print('EXTEND',d.species,d.split,len(names),'methods, scratch GiB',round(need/2**30,2),flush=True)
    rows=np.memmap(work/'id',mode='w+',dtype='int64',shape=(total,))
    gt=np.memmap(work/'gt',mode='w+',dtype='int8',shape=(total,ns))
    scores=np.memmap(work/'scores',mode='w+',dtype='float64',shape=(len(names),total))
    sizes=np.array([(d.y==p).sum() for p in d.names])
    need_dist=any(x in g.RANKS[35:] for x in names) or any(x.endswith(('_emp','_alleles','_hwe')) for x in names)
    class NoDist:
        def summarize(self,c):
            import reference_rank
            return np.zeros((len(c),len(reference_rank.DIST_NAMES))),None,None
    lookup=g.DistanceLookup(sizes,90,.5,lookup_mib=8192) if need_dist else NoDist()
    cursor=0
    for start in range(0,len(d.h['gt']),8192):
        end=start+8192
        mask=((d.h['s2_mask'][start:end,d.idx//8]>>(d.idx%8))&1).astype(bool)
        if not mask.any():continue
        ids=start+np.flatnonzero(mask); x=d.h['gt'][start:end][mask]
        ix=slice(cursor,cursor+len(ids)); cursor+=len(ids)
        rows[ix]=ids;gt[ix]=x
        tr=x[:,d.train]
        c=np.stack([np.stack([(tr[:,d.y==p]==v).sum(axis=1) for v in range(3)],axis=1) for p in d.names],axis=1)
        sc=g.score(c,ids,lookup)
        for j,r in enumerate(names):scores[j,ix]=sc[r]
    req(cursor==total,'S2 count mismatch')
    del lookup
    for j,r in enumerate(names):
        rr,v=ranks[r]; k=tag(r,'global05')
        take=len(rr);audit_len=len(panels[k])
        for tail,take in tail_batches(rows,scores[j],rr,v,r,audit):
            old=panels[k]; z=np.searchsorted(rows,old)
            req(np.all(z<len(rows)) and np.array_equal(rows[z],old),'Panel outside S2')
            for t in range(0,len(tail),8192):
                ids=np.r_[z,tail[t:t+8192]]
                local=gt[ids][:,d.train]
                z=ids[append_ld(range(len(z)),local,np.arange(len(z),len(ids)),MAX)]
                if len(z)==MAX:break
            panels[k]=np.array(rows[z])
            if len(z)==MAX:break
        req(not np.isin(panels[k][audit_len:],rr).any(),'Old candidate appeared twice')
        print('LD',r,'old',len(rr),'pool searched up to',take,'kept',len(panels[k]),flush=True)
    union=np.unique(np.concatenate(list(panels.values())))
    ii=np.searchsorted(rows,union)
    req(np.array_equal(rows[ii],union),'Union not in S2')
    return union,np.array(gt[ii])

def source_blocks(d):
    path=g.workdir(d)
    if d.row.inner_fold:
        for mode in L:
            for tier in ['small','large']:
                q=path/'grid'/mode/tier
                yield q,mode,tier,None
    else:
        yield path/'outer',None,None,None
        # R32 can contain additional outer configurations not selected again in R34.
        q=d.r/'08_validation/grid_verified_r32'/d.split/'outer'
        if (q/'DONE').exists():
            old,sig=extend.original(d,'outer',list(json.loads((q/'parameters.json').read_text())['checksums']))
            yield old,None,None,sig

def collect(d,ranks):
    prior={};oldld={};fail={};sources={}
    if d.row.inner_fold:oldld=g.panel_set(d,'global05')
    for q,mode,tier,legacy in source_blocks(d):
        f,ids,names,truth,pred=verify.check_result(d,q,mode,tier,expected_legacy=legacy)
        ps=readnp(q/'panels.npz'); sources[str(q.relative_to(d.root))]=g.sha(q/'parameters.json')
        seen=set()
        for i,row in enumerate(f.itertuples(index=False)):
            r,l,c,n=row.ranking,row.ld,row.classifier,int(row.panel_size)
            if r not in R or l not in L or c not in C or n not in S: continue
            if legacy and c not in g.BASE_MODELS:continue
            key=(r,l,c,n); mark=tag(r,l)
            if mark not in seen:
                p=ps[r if mode else mark]
                if l=='none':req(np.array_equal(p,ranks[r][0]),'Wrong raw panel '+mark)
                else:
                    base=oldld.setdefault(r,p)
                    req(np.array_equal(p,base) and np.array_equal(ranks[r][0][np.isin(ranks[r][0],p)],p),'Wrong LD panel '+mark)
                seen.add(mark)
            if row.status!='ok':
                fail.setdefault(key,row.status);continue
            req(len(ps[r if mode else mark])>=n,'Incomplete cached panel')
            if key not in prior:
                prior[key]=(pred[i].copy(),'r32' if legacy else 'r34')
    return oldld,prior,fail,sources

def prepare(d):
    p=folder(d)/'prepared'; sig=prep_sig(d)
    if g.check_done(p,sig):print('SKIP prepared',d.split);return
    ranks=g.load_rank(d)
    req(set(ranks)==set(R),'Methods differ from R34')
    oldld,prior,fail,sources=collect(d,ranks)
    allr,allg,_,_=g.candidate_data(d)
    panels={};need=[];audit=[];prefix_audit=[]
    for r in R:
        rr,_=ranks[r]
        req(len(rr)>=MAX or len(rr)<g.POOL,'Unexpected ranking length')
        panels[tag(r,'none')]=rr[:MAX].copy()
        if r in oldld:keep=oldld[r][:MAX].copy()
        else:
            train=allg[g.locate(allr,rr)][:,d.train]
            keep=rr[append_ld([],train,np.arange(len(rr)),MAX)]
        panels[tag(r,'global05')]=keep
        if len(keep)<MAX and len(rr)==g.POOL:need.append(r)
        audit.append([r,len(rr),len(keep),r in oldld])
    if need:
        temp=Path(os.environ.get('R35_TMP') or os.environ.get('SLURM_TMPDIR') or os.environ.get('TMPDIR') or '/tmp')
        temp.mkdir(parents=True,exist_ok=True)
        with tempfile.TemporaryDirectory(dir=temp,prefix='r35-') as t:
            union,gt=stream_tail(d,need,ranks,panels,Path(t),prefix_audit)
    else:
        union=np.unique(np.concatenate(list(panels.values())))
        gt=allg[g.locate(allr,union)]
    for r in R:
        a=panels[tag(r,'global05')];req(len(np.unique(a))==len(a),'Duplicate SNP')
        if r in oldld:req(np.array_equal(a[:len(oldld[r])],oldld[r][:MAX]),'Changed LD prefix')
        if len(a)>1:
            x=gt[g.locate(union,a)][:,d.train]
            b=panel_conflicts(x,x);np.fill_diagonal(b,False)
            req(not b.any(),'LD violation '+r)
    # Original candidate genotypes must agree with the expanded S2 data.
    shared,i,j=np.intersect1d(union,allr,return_indices=True)
    req(np.array_equal(gt[i],allg[j]),'Genotype cache mismatch')
    keys=configs()
    old=np.full((len(keys),len(d.val)),255,dtype='u1')
    src=[]
    for i,key in enumerate(keys):
        if key in prior:old[i],origin=prior[key]
        else:origin=fail.get(key,'not_evaluated')
        src.append(origin)
    print('PREPARED',d.split,len(prior),'verified OK out of',len(keys),flush=True)
    with stage(p,sig) as t:
        np.savez_compressed(t/'panels.npz',**panels)
        np.savez_compressed(t/'inputs.npz',rows=union,gt=gt,old=old,origin=np.array(src))
        ts(pd.DataFrame([a+[len(panels[tag(a[0],'global05')])] for a in audit],columns=['ranking','pool34','LD34_capped','LD_cached','LD35']),t/'availability.tsv')
        (t/'prefix_audit.json').write_text(json.dumps(prefix_audit,indent=2))
        (t/'sources.json').write_text(json.dumps(sources,indent=2))
        ts(d.metadata(union).drop(columns='rank'),t/'loci.tsv.gz')

ORIGINAL={'pipeline.py':'42914e92c47c94bd28bc71dbf6f4e26d27ee6c8860e781a638216bd12ba26a34',
          'summary.py':'c5268b945226d254982aed130f9f429058b15872b4766f1c8dc23fe8b721384b'}
def prep_sig(d):
    sig=signature(d);sig['sources']=check_source(d)
    receipt=folder(d)/'prepared'/'parameters.json'
    if receipt.is_file():
        previous=json.loads(receipt.read_text())['signature']
        if previous.get('code')==ORIGINAL:
            req(sig['code']['summary.py']==ORIGINAL['summary.py'],'Unexpected summary module')
            sig['code']=ORIGINAL.copy()
        req(sig==previous,'Changed prepared inputs '+str(receipt))
    return sig
def result_sig(d):
    p=folder(d)/'prepared'
    sig=prep_sig(d)
    req(json.loads((p/'parameters.json').read_text())['signature']==sig and (p/'DONE').is_file(),'Changed prepared inputs')
    return dict(inputs=g.sha(p/'parameters.json'),version=RUN,classifiers=C,code=sig['code'])
def packet_id(panel,n):
    return hashlib.sha256(np.asarray(panel[:n],dtype='<i8').tobytes()).digest()

def train(d,x,c,n):
    if c=='svm':
        a=x[:n,d.train]; b=x[:n,d.val]
        X,Z,_=engine.impute(a,b)
        y=np.searchsorted(d.names,d.y)
        for iterations in (100000,1000000):
            m=engine.model(c).set_params(max_iter=iterations)
            with warnings.catch_warnings(record=True) as logs:
                warnings.simplefilter('always',ConvergenceWarning)
                m.fit(X,y)
            if not any(issubclass(w.category,ConvergenceWarning) for w in logs):break
        else:return None
        pred=d.names[m.predict(Z).astype(int)].astype(object)
        pred[(b>=0).sum(axis=0)==0]='UNASSIGNED'
    else:
        with warnings.catch_warnings(record=True) as logs:
            warnings.simplefilter('always',ConvergenceWarning)
            pred=g.fit_predict(d,x,c,n)
        if any(issubclass(w.category,ConvergenceWarning) for w in logs):return None
    return pred

def encode(d,pred):
    labels=np.append(d.names,'UNASSIGNED')
    req(len(pred)==len(d.val) and np.isin(pred,labels).all(),'Bad predictions')
    ids=np.searchsorted(d.names,pred)
    ids[pred=='UNASSIGNED']=len(d.names)
    return ids.astype('u1')

def metrics(pr,y,names):
    good=(pr!=255).all(axis=1)
    ok=pr[good]
    req(np.all(pr[~good]==255) and np.all(ok<=len(names)),'Invalid prediction')
    m={};rs=[];fs=[]
    for j,name in enumerate(names):
        n=(y==j).sum();req(n>0,'Missing group')
        tp=(ok[:,y==j]==j).sum(axis=1)
        rs.append(tp/n);fs.append(2*tp/(n+(ok==j).sum(axis=1)))
        m['recall_'+name]=rs[-1]
    m.update(balanced_accuracy=np.mean(rs,axis=0),min_recall=np.min(rs,axis=0),accuracy=(ok==y).mean(axis=1),macro_f1=np.mean(fs,axis=0),n_unassigned=(ok==len(names)).sum(axis=1))
    return pd.DataFrame(m,index=np.flatnonzero(good)).reindex(range(len(pr)))

def atomic_packet(p,**payload):
    h=hashlib.sha256()
    for k in sorted(payload):h.update(np.asarray(payload[k]).tobytes())
    with tempfile.NamedTemporaryFile(dir=p.parent,delete=False) as f:
        np.savez_compressed(f,**payload,checksum=h.hexdigest())
    Path(f.name).replace(p)

def read_packet(p,sig):
    payload=readnp(p);checksum=str(payload.pop('checksum'))
    h=hashlib.sha256()
    for k in sorted(payload):h.update(np.asarray(payload[k]).tobytes())
    req(h.hexdigest()==checksum and str(payload['sig'])==sig,'Checkpoint mismatch '+str(p))
    return payload

def fit(d):
    root=folder(d);prep=root/'prepared';out=root/'grid'
    sig=result_sig(d)
    if g.check_done(out,sig):print('SKIP grid',d.split);return
    req(sig['code']!=ORIGINAL,'Use the original R35 worker for a legacy preparation')
    req(g.check_done(prep,prep_sig(d)),'Missing prepared data')
    panels=readnp(prep/'panels.npz');a=readnp(prep/'inputs.npz')
    old=a['old'];src=a['origin'];keys=configs();pr=old.copy()
    conflicts=set();memo={};batch=len(C)*len(S);status=np.full(len(keys),'pending',dtype='<U32')
    origin=np.zeros(len(keys),dtype='<U32')
    ids={(r,l,n):packet_id(v,n) for l in L for r in R for v in [panels[tag(r,l)]] for n in S if len(v)>=n}
    for i,(r,l,c,n) in enumerate(keys):
        if src[i] in ('r34','r32'):
            req((r,l,n) in ids and np.all(old[i]<=len(d.names)),'Bad imported row')
            token=(c,ids[r,l,n])
            if token in memo and not np.array_equal(memo[token],old[i]):conflicts.add(token)
            memo.setdefault(token,old[i])
            origin[i]=src[i];status[i]='ok'
    # Preserve conflicting historical predictions only under their original keys.
    for token in conflicts:memo.pop(token,None)
    if conflicts:print('Historical prefix conflicts',len(conflicts),flush=True)
    cp=root/'checkpoints';cp.mkdir(exist_ok=True)
    for u,(l,r) in enumerate(itertools.product(L,R)):
        name=tag(r,l);p=cp/(name+'.npz');sl=slice(u*batch,(u+1)*batch)
        stamp=digest([sig,name])
        if p.exists():
            z=read_packet(p,stamp)
            pr[sl]=z['pr'];origin[sl]=z['origin'];status[sl]=z['status']
            for i in range(sl.start,sl.stop):
                _,_,c,n=keys[i]
                if status[i]=='ok' and origin[i] not in ('r34','r32'):memo.setdefault((c,ids[r,l,n]),pr[i])
            continue
        rows=panels[name];x=a['gt'][g.locate(a['rows'],rows)]
        tr=x[:,d.train]
        variable=np.maximum.accumulate(np.where(tr>=0,tr,-1).max(axis=1)>np.where(tr>=0,tr,3).min(axis=1))
        for j,c in enumerate(C):
            todo={}
            for b,n in enumerate(S):
                i=u*batch+j*len(S)+b
                if status[i]=='ok':continue
                if n>len(x):status[i]='insufficient_candidates';origin[i]='unavailable';continue
                token=(c,ids[r,l,n])
                if token in memo:
                    pr[i]=memo[token];status[i]='ok';origin[i]='same_panel';continue
                if c in ('catboost','gaussian_nb') and not variable[n-1]:
                    status[i]='constant_features';origin[i]='unavailable';continue
                todo[n]=i
            if not todo:continue
            if c in ('hwe','hwe_shrink','empirical'):
                predictions=g.likelihood_curve(d,x,c,sorted(todo))
            else:
                predictions=((n,train(d,x,c,n)) for n in todo)
            for n,pred in predictions:
                i=todo[n]
                origin[i]='retry' if src[i]=='nonconverged' else 'new'
                if pred is None:status[i]='nonconverged';continue
                pr[i]=encode(d,pred);memo[c,ids[r,l,n]]=pr[i];status[i]='ok'
        req('pending' not in status[sl],'Unfinished packet')
        atomic_packet(p,sig=stamp,pr=pr[sl],origin=origin[sl],status=status[sl])
        print('CHECKPOINT',d.species,d.split,u+1,len(R)*len(L),name,flush=True)
    imported=np.isin(src,['r34','r32'])
    req(np.array_equal(pr[imported],old[imported]) and np.array_equal(origin[imported],src[imported]),'Imported prediction changed')
    req(np.array_equal(status=='ok',(pr!=255).all(axis=1)),'Invalid statuses')
    y=np.searchsorted(d.names,d.pops[d.val]).astype('u1')
    df=pd.DataFrame(keys,columns=KEY)
    df['species']=d.species;df['split']=d.split;df['origin']=origin;df['source_status']=src;df['status']=status
    df['available_snps']=[len(panels[tag(r,l)]) for r,l,c,n in keys]
    df=pd.concat([df,metrics(pr,y,d.names)],axis=1)
    with stage(out,sig) as t:
        ts(df,t/'metrics.tsv.gz')
        np.savez_compressed(t/'predictions.npz',predictions=pr,eval_ids=d.samples.sample_id.iloc[d.val].to_numpy(dtype=str),truth=y,classes=d.names,**{k:df[k].to_numpy(dtype=int if k=='panel_size' else str) for k in KEY})
        ts(df.groupby(['origin','status']).size().reset_index(name='n'),t/'audit.tsv')
    verify.check_result(d,out,expected_legacy=sig)
    print('GRID PASS',d.species,d.split,df.groupby(['origin','status']).size().to_dict(),flush=True)

def preflight():
    for c in C:g.supported(c)
    all_tasks=manifest()
    print('Versions',g.versions())
    for sp,split,part in all_tasks:
        d=engine.Data(ROOT,sp,split)
        try:check_source(d)
        finally:d.close()
    req(len(all_tasks)==160,'Manifest incorrect')
    print('PREFLIGHT PASS',len(all_tasks),'splits,',len(configs()),'cells each',flush=True)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('action',choices=['preflight','prepare','fit','manifest'])
    p.add_argument('sp',nargs='?',choices=g.SPECIES);p.add_argument('split',nargs='?')
    a=p.parse_args()
    if a.action=='preflight':return preflight()
    if a.action=='manifest':
        for item in manifest():print(*item,sep='\t')
        return
    d=engine.Data(ROOT,a.sp,a.split)
    try:
        req(d.split!='full','Only CV folds')
        with lock(folder(d)/'.lock'):
            (prepare if a.action=='prepare' else fit)(d)
    finally:d.close()
if __name__=='__main__':main()
