"""Training-only SNP selection and population assignment for existing S2 caches."""
import importlib.util
import inspect
import json
from pathlib import Path
import numpy as np
import pandas as pd
import h5py
from scipy.special import xlogy
from sklearn.linear_model import LogisticRegression
from sklearn.svm import LinearSVC, SVC
from sklearn.ensemble import ExtraTreesClassifier, RandomForestClassifier
from sklearn.metrics import f1_score

SIZES = [1,2,3,5,10,15,20,30,40,50,75,100,150,200,300,500,750,1000,2000,5000]
TARGETS = {'P80':(.8,.7),'P90':(.9,.8),'P95':(.95,.9),'P99':(.99,.95)}
BASE = ('random','max_delta_AF','mean_pairwise_delta_AF')

def load_module(path):
    spec=importlib.util.spec_from_file_location(path.stem,path)
    mod=importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod

def require(ok,msg):
    if not ok: raise ValueError(msg)

class Data:
    def __init__(self,root,species,split):
        self.root=Path(root); self.r=self.root/'results'/species
        self.cache=self.r/'02_genotypes/s2'; self.species=species; self.split=split
        require((self.cache/'DONE').read_text().strip()=='FULL','S2 not FULL')
        self.samples=pd.read_csv(self.cache/'samples.tsv',sep='\t',dtype={'sample_id':str,'relatedness_group':str})
        self.splits=pd.read_csv(self.cache/'splits.tsv',sep='\t')
        match=self.splits[self.splits.split==split]
        require(len(match)==1,'Unknown split')
        self.row=match.iloc[0]; self.idx=int(self.row.mask_index)
        self.pops=self.samples.population.to_numpy(str); self.names=np.unique(self.pops)
        require(not self.samples.sample_id.duplicated().any(),'Duplicate samples')
        require(np.array_equal(self.samples.matrix_index.to_numpy(),np.arange(len(self.samples))),'Sample index order')
        self.h=h5py.File(self.cache/'genotypes.h5','r')
        require(self.h['sample_ids'].asstr()[:].tolist()==self.samples.sample_id.tolist(),'Sample order')
        self.train=np.flatnonzero(self.h['train_membership'][:,self.idx])
        self.val=np.array([],dtype=int)
        if split=='full':
            require(len(self.train)==len(self.samples),'Full mask not full')
        else:
            cv=pd.read_csv(self.r/'03_cv_splits/cv_splits.tsv',sep='\t',dtype={'sample_id':str,'relatedness_group':str})
            s=cv[(cv['repeat']==self.row['repeat'])&(cv.outer_fold==self.row.outer_fold)]
            o=s[s.inner_fold==0]
            def indices(frame,role):
                a=frame[frame.role==role]
                ix=a.matrix_index.to_numpy(int)
                require(len(ix)==len(set(ix)) and np.all((ix>=0)&(ix<len(self.samples))),f'Bad {role}')
                require(a.population.tolist()==self.samples.population.iloc[ix].tolist(),f'Population mismatch {role}')
                require(a.sample_id.tolist()==self.samples.sample_id.iloc[ix].tolist(),f'ID mismatch {role}')
                require(a.relatedness_group.tolist()==self.samples.relatedness_group.iloc[ix].tolist(),f'Group mismatch {role}')
                return np.sort(ix)
            otr,ote=indices(o,'outer_train'),indices(o,'outer_test')
            require(not set(otr)&set(ote) and len(otr)+len(ote)==len(self.samples),'Outer partition')
            if int(self.row.inner_fold)>0:
                f=s[s.inner_fold==self.row.inner_fold]
                tr,va=indices(f,'inner_train'),indices(f,'inner_validation')
                require(set(tr)|set(va)==set(otr),'Inner partition != outer train')
                require(not (set(tr)|set(va))&set(ote),'Outer test leakage')
            else: tr,va=otr,ote
            require(np.array_equal(tr,self.train),'Membership mismatch')
            require(not set(tr)&set(va),'Overlapping train/test')
            groups=self.samples.relatedness_group.to_numpy()
            require(not set(groups[tr])&set(groups[va]),'Relatedness leakage')
            require(not set(groups[otr])&set(groups[ote]),'Outer relatedness leakage')
            self.val=va
        require(len(self.train)==int(self.row.n_train),'Train size mismatch')
        require(set(self.pops[self.train])==set(self.names),'Missing train class')
        if len(self.val): require(set(self.pops[self.val])==set(self.names),'Missing validation class')
        self.y=self.pops[self.train]
        self.pilot=load_module(Path(__file__).with_name('pilot.py'))
        self.stats=load_module(Path(__file__).with_name('popstats.py'))
    def blocks(self):
        # Same S2 layout and sorted class order as 06_population_stats.py; one
        # pass extends AC/AN to full genotype counts instead of rereading.
        seen=0
        for start in range(0,len(self.h['gt']),8192):
            end=min(start+8192,len(self.h['gt']))
            mask=((self.h['s2_mask'][start:end,self.idx//8]>>(self.idx%8))&1).astype(bool)
            if not mask.any(): continue
            rows=start+np.flatnonzero(mask)
            g=self.h['gt'][start:end][mask][:,self.train]
            require(np.all((g>=-1)&(g<=2)),'Invalid GT')
            counts=np.stack([np.stack([(g[:,self.y==p]==v).sum(1) for v in range(3)],axis=1) for p in self.names],axis=1)
            seen+=len(rows)
            require(np.all(counts.sum(2)>0),'No calls in class')
            yield rows,counts
        require(seen==int(self.row.n_S2),'S2 count mismatch')
    def take(self,key,rows):
        # Read contiguous chunk slices, avoiding extremely slow HDF5 fancy selection.
        rows=np.asarray(rows,dtype=np.int64)
        u,inv=np.unique(rows,return_inverse=True)
        ds=self.h[key];
        if not len(u): return np.empty((0,)+ds.shape[1:],dtype=ds.dtype)
        require(np.all((u>=0)&(u<len(ds))), 'SNP row out of range')
        result=np.empty((len(u),)+ds.shape[1:],dtype=ds.dtype)
        chunk=ds.chunks[0] if ds.chunks else 8192
        for a,b in zip(np.r_[0,np.flatnonzero(np.diff(u//chunk))+1],np.r_[np.flatnonzero(np.diff(u//chunk))+1,len(u)]):
            start=int(u[a]//chunk*chunk)
            result[a:b]=ds[start:min(start+chunk,len(ds))][u[a:b]-start]
        return result[inv]
    def metadata(self,rows):
        return pd.DataFrame({'rank':np.arange(1,len(rows)+1),'row_index':rows,'chrom':self.h['chrom_names'].asstr()[:][self.take('chrom_code',rows)],'pos':self.take('pos',rows),'ref':self.take('ref',rows).astype(str),'alt':self.take('alt',rows).astype(str)})
    def close(self): self.h.close()

def entropy(p,axis=-1): return -xlogy(p,p).sum(axis=axis)
def div(a,b): return np.divide(a,b,out=np.zeros_like(a,dtype=float),where=b!=0)
def hwe(p): return np.stack([(1-p)**2,2*p*(1-p),p*p],axis=-1)
def af(counts):
    n=counts.sum(2); ac=counts[:,:,1]+2*counts[:,:,2]
    return ac,2*n

def corr2(g,conditional=False,y=None,min_overlap=0.8):
    # Exact pairwise-complete Pearson r² on genotype dosage or class-centered residuals.
    a=g.astype(np.float64); valid=(a>=0)
    if conditional:
        for cls in np.unique(y):
            ii=y==cls; q=a[:,ii]; v=valid[:,ii]
            mu=div(np.where(v,q,0).sum(1),v.sum(1))
            a[:,ii]=q-mu[:,None]
    a=np.where(valid,a,0).astype(np.float64); v=valid.astype(np.float64)
    k=len(a); out=np.empty((k,k),np.float64)
    for start in range(0,k,256):
        sl=slice(start,min(start+256,k)); x=a[sl]; w=v[sl]
        n=w@v.T; sx=x@v.T; sy=w@a.T
        vx=(x*x)@v.T-div(sx*sx,n); vy=w@(a*a).T-div(sy*sy,n)
        cov=x@a.T-div(sx*sy,n)
        rr=np.full(n.shape,np.nan,dtype=np.float64)
        ok=(n>=max(3,np.ceil(min_overlap*g.shape[1])))&(vx>1e-6)&(vy>1e-6)
        np.divide(cov*cov,vx*vy,out=rr,where=ok)
        out[sl]=np.clip(rr,0,1)
    np.fill_diagonal(out,1)
    return out

def greedy_filter(R,chrom,pos,threshold=None,window=None,physical=None,limit=5000):
    keep=[]; alive=np.ones(len(chrom),bool)
    for j in range(len(chrom)):
        if not alive[j]: continue
        keep.append(j)
        if len(keep)>=limit: break
        near=(chrom==chrom[j])&(np.abs(pos.astype(np.int64)-int(pos[j]))<= (physical if physical is not None else window or 0))
        if physical is not None: bad=near
        else:
            bad=(~np.isfinite(R[j]))|(R[j]>threshold+1e-12)
            if window is not None: bad &= near
        alive[j: ] &= ~bad[j:]
    return np.asarray(keep,int)

def soft_filter(R,score,limit,lam=1):
    score=np.maximum(np.asarray(score,float),0); red=np.zeros(len(score)); used=np.zeros(len(score),bool); out=[]
    for _ in range(min(limit,len(score))):
        s=score*(1-red)**lam; s[used]=-np.inf
        j=int(np.argmax(s))
        if not np.isfinite(s[j]) or s[j]<=0: break
        out.append(j); used[j]=True
        red=np.maximum(red,np.nan_to_num(R[j],nan=1.))
    return np.asarray(out,int)

def balance(B,limit,kind):
    acc=np.zeros(B.shape[1]); used=np.zeros(len(B),bool); result=[]
    for _ in range(min(limit,len(B))):
        a=B+acc
        if kind=='maximin': score=a.min(1); secondary=np.log(.1+a).sum(1)
        else: score=np.log(.1+a).sum(1); secondary=B.mean(1)
        score[used]=-np.inf
        j=int(np.lexsort((-secondary,-score))[0]); result.append(j); used[j]=True; acc+=B[j]
    return np.array(result,int)

def impute(gtr,gte=None):
    tr=gtr.astype(np.float32); tr[tr<0]=np.nan
    mu=np.nanmean(tr,axis=1); require(np.isfinite(mu).all(),'No train genotypes')
    def fill(g):
        return np.where(g<0,mu[:,None],g).T.astype(np.float32)
    return fill(gtr),None if gte is None else fill(gte),mu

def logistic(kind):
    kwargs={'solver':'lbfgs','C':1.,'max_iter':1000,'class_weight':'balanced','random_state':42}
    # sklearn >=1.10 removed penalty; >=1.8 deprecates it.
    if kind in ('lr_l1','lr_en'):
        kwargs.update(solver='saga',max_iter=1500,l1_ratio=1. if kind=='lr_l1' else .5)
        if tuple(int(x) for x in __import__('sklearn').__version__.split('.')[:2]) < (1,8):
            kwargs['penalty']='l1' if kind=='lr_l1' else 'elasticnet'
            if kind=='lr_l1': kwargs.pop('l1_ratio',None)
    return LogisticRegression(**kwargs)

def model(name):
    if name.startswith('lr_'): return logistic(name)
    if name=='svm': return LinearSVC(C=.1,dual=True,class_weight='balanced',max_iter=5000,random_state=42)
    if name=='rbf': return SVC(C=1.,kernel='rbf',class_weight='balanced')
    if name=='extra': return ExtraTreesClassifier(n_estimators=100,class_weight='balanced',n_jobs=1,random_state=42,max_features='sqrt')
    if name=='rf': return RandomForestClassifier(n_estimators=100,class_weight='balanced',n_jobs=1,random_state=42)
    raise ValueError(name)

def model_rank(g,y,kind):
    X,_,_=impute(g)
    m=model(kind); m.fit(X,y)
    v=m.feature_importances_ if hasattr(m,'feature_importances_') else np.linalg.norm(np.atleast_2d(m.coef_),axis=0)
    return np.lexsort((np.arange(len(v)),-v)),v

def likelihood(gtr,gte,y,names,size,kind):
    gtr=gtr[:size]; gte=gte[:size]; ll=[]
    for cls in names:
        x=gtr[:,y==cls]; c=np.stack([(x==v).sum(1) for v in range(3)],axis=1)
        if kind=='empirical': pr=(c+.5)/(c.sum(1,keepdims=True)+1.5)
        elif kind=='hwe_shrink':
            # Fixed shrinkage towards pooled AF, equivalent to 10 pseudoalleles.
            total=(gtr>=0).sum(1)*2; pooled=(np.maximum(gtr,0).sum(1)+.5)/(total+1)
            p=(c[:,1]+2*c[:,2]+.5+10*pooled)/(2*c.sum(1)+11); pr=hwe(p)
        else:
            p=(c[:,1]+2*c[:,2]+.5)/(2*c.sum(1)+1); pr=hwe(p)
        terms=np.take_along_axis(np.log(pr),np.maximum(gte,0),axis=1)
        ll.append(np.where(gte>=0,terms,0).sum(0))
    ll=np.stack(ll,1); pred=names[ll.argmax(1)].astype(object)
    ties=np.isclose(ll,ll.max(1,keepdims=True),atol=1e-10,rtol=0).sum(1)!=1
    pred[ties|((gte>=0).sum(0)==0)]='UNASSIGNED'
    return pred

def predict(d,g,kind,size):
    tr=g[:size,d.train]; te=g[:size,d.val]
    if kind=='hwe':
        return next(d.pilot.predict_curve(tr,te,d.y,d.names,[size]))[1]
    if kind in ('empirical','hwe_shrink'): return likelihood(tr,te,d.y,d.names,size,kind)
    X,Z,_=impute(tr,te); m=model(kind)
    m.fit(X,d.y); pred=m.predict(Z).astype(object)
    pred[(te>=0).sum(0)==0]='UNASSIGNED'
    return pred

def metrics(truth,pred,names):
    recall={str(p):float(np.mean(pred[truth==p]==p)) for p in names}
    return {'accuracy':float(np.mean(pred==truth)),'balanced_accuracy':float(np.mean(list(recall.values()))),
        'min_recall':min(recall.values()),'macro_f1':float(f1_score(truth,pred,labels=names,average='macro',zero_division=0)),
        'n_unassigned':int((pred=='UNASSIGNED').sum()),**{'recall_'+p:r for p,r in recall.items()}}
