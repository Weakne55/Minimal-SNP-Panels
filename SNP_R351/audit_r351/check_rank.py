"""Numerical cross-check of all ranking columns. Run from SNP_R351."""
import sys, warnings, hashlib, itertools
from pathlib import Path
import numpy as np
import pandas as pd
import allel
from scipy import stats, optimize
from scipy.spatial.distance import jensenshannon
from sklearn.metrics import mutual_info_score, normalized_mutual_info_score
sys.path.insert(0,str(Path.cwd()))
from src.ranking import score_all,ordered
from src.config import RANKS
sys.path.insert(0,str(Path('archive/snp_grid_r351/base34').resolve()))
import ranking as old
out=Path(__file__).resolve().parent

def rand(row):
    # Independent scalar implementation of specified deterministic control.
    mask=(1<<64)-1
    key=int.from_bytes(hashlib.blake2b(b'random-order:42',digest_size=8).digest(),'little')
    a=(int(row)+key+0x9E3779B97F4A7C15)&mask
    b=((a^(a>>30))*0xBF58476D1CE4E5B9)&mask
    c=((b^(b>>27))*0x94D049BB133111EB)&mask
    return ((c^(c>>31))>>11)/(2**53)

def divs(p,q):
    kl=lambda a,b: sum(i*np.log(i/j) for i,j in zip(a,b))
    ren=lambda a,b: np.log(sum(i*i/j for i,j in zip(a,b)))
    cf=lambda t: sum(i**t*j**(1-t) for i,j in zip(p,q))
    best=optimize.minimize_scalar(cf,method="bounded",bounds=(0,1),options={'xatol':1e-13})
    assert best.success
    v=dict(bhattacharyya=-np.log(cf(.5)),hellinger=np.linalg.norm(np.sqrt(p)-np.sqrt(q))/np.sqrt(2),
           tv=sum(max(i-j,0) for i,j in zip(p,q)),kl_max=max(kl(p,q),kl(q,p)),
           jeffreys=kl(p,q)+kl(q,p),js=jensenshannon(p,q)**2,chernoff=-np.log(best.fun),
           renyi2_max=max(ren(p,q),ren(q,p)))
    if len(p)==3: v['wasserstein']=stats.wasserstein_distance([0,1,2],[0,1,2],p,q)
    return v

def read_one(z,y,r):
    calls=z>=0
    z,y=z[calls],y[calls]
    groups=[np.flatnonzero(y==k).tolist() for k in np.unique(y)]
    g=[z[ix] for ix in groups]
    k=len(g)
    n=np.array(list(map(len,g)))
    p=np.array([v.mean()/2 for v in g])
    ps=np.array([(sum(v)+.5)/(2*len(v)+1) for v in g])
    pairs=list(itertools.combinations(range(k),2))
    changes=lambda a: np.array([abs(a[i]-a[j]) for i,j in pairs])
    d=changes(p)
    private=[v[v>0].sum() for v in [p,1-p] if np.count_nonzero(v)==1]
    h=lambda v: 1-v**2-(1-v)**2
    hs=h(p).mean(); ht=h(p.mean())
    t=dict(random=rand(r),max_delta_AF=np.ptp(p),mean_pairwise_delta_AF=np.mean(d),min_delta_AF=min(d),
           rms_delta_AF=np.linalg.norm(d)/np.sqrt(len(d)),af_variance=np.mean((p-p.mean())**2),
           mean_smoothed_delta_AF=np.mean(changes(ps)),max_one_vs_rest_delta_AF=max(abs(p[i]-z[y!=i].mean()/2) for i in range(k)),
           max_ovr_equal=max(abs(p[i]-np.delete(p,i).mean()) for i in range(k)),
           private_allele_count=len(private),private_allele_strength=sum(private),
           fixed_difference_count=int((p==1).sum()*(p==0).sum()),nei_gst=1-hs/ht if ht else np.nan,
           jost_D=(1-(1-ht)/(1-hs))*k/(k-1))
    dip=np.column_stack([z>=1,z==2]).astype('i1')[None,:,:]
    def wc(ix):
        a,b,c=allel.weir_cockerham_fst(dip,ix,max_allele=1)
        den=(a+b+c)[0,1]
        return a[0,1]/den if den>0 else np.nan
    t['weir_cockerham_theta']=wc(groups)
    w=[wc([groups[i],groups[j]]) for i,j in pairs]
    ac=[np.array([[2*len(v)-v.sum(),v.sum()]]) for v in g]
    nums,dens=np.array([allel.hudson_fst(ac[i],ac[j]) for i,j in pairs])[:,:,0].T
    t['hudson_fst_global']=nums.sum()/dens.sum() if dens.sum() else np.nan
    for name,val in [('wc_pair',w),('hudson_fst_pair',nums[dens>0]/dens[dens>0])]:
        valid=np.array(val)[np.isfinite(val)]
        for op in ('mean','min','max'):
            t[name+'_'+op]=getattr(np,op)(valid) if len(valid) else np.nan
    c=np.array([np.bincount(v,minlength=3) for v in g])
    table=c[:,c.sum(0)>0]
    t['chi2']=stats.chi2_contingency(table,correction=False).statistic
    t['g_test']=stats.chi2_contingency(table,correction=False,lambda_='log-likelihood').statistic
    t['cramers_v']=stats.contingency.association(table) if table.shape[1]>1 else np.nan
    t['anova_F']=stats.f_oneway(*g).statistic if np.ptp(z) else np.nan
    within=np.mean([v.var() for v in g])
    t['fisher_score_equal']=np.var([v.mean() for v in g])/within
    t['kruskal_wallis']=stats.kruskal(*g).statistic if np.ptp(z) else np.nan
    eq=c/n[:,None]
    info=lambda mat: np.mean([stats.entropy(v,mat.mean(0)) for v in mat])
    t['rosenberg_In']=info(np.column_stack([p,1-p]))
    t['genotype_MI']=info(eq)
    t['genotype_MI_empirical_prior']=mutual_info_score(y,z)
    t['normalized_genotype_MI']=info(eq)/stats.entropy(eq.mean(0)) if np.ptp(z) else np.nan
    t['nmi_symmetric']=normalized_mutual_info_score(y,z,average_method='geometric') if np.ptp(z) else np.nan
    probs={'alleles':np.column_stack([1-ps,ps]),'emp':np.array([(v+.5)/(v.sum()+1.5) for v in c]),
           'hwe':stats.binom.pmf(np.arange(3)[None,:],2,ps[:,None])}
    for model,mat in probs.items():
        if model!='alleles':
            t['bayes_single_snp'+('_emp' if model=='emp' else '')]=sum(mat.max(axis=0))/k
        distances=[divs(mat[i],mat[j]) for i,j in pairs]
        for metric in distances[0]:
            t[metric+'_'+model]=np.mean([v[metric] for v in distances])
    assert set(t)==set(RANKS)
    return t

def trial(sizes,seed):
    rng=np.random.default_rng(seed)
    y=np.repeat(np.arange(len(sizes)),sizes)
    X=rng.binomial(2,rng.uniform(size=(len(sizes),48))[y])
    X[:,0]=0;X[:,1]=1;X[:,2]=2*(y>0);X[:,3]=0;X[0,3]=1
    X[:,4]=2*(y==0);X[y==1,4]=1
    X[:,5]=0;X[y==1,5]=2;X[y==0,5]=rng.integers(3,size=sizes[0])
    X[:,6]=2;X[1,6]=0
    X[:,7]=1;X[y==0,7]=np.arange(sizes[0])%2*2
    # one group large enough for a missing genotype at CR>=90%
    if max(sizes)>=10:
        X[np.flatnonzero(y==np.argmax(sizes))[0],8::2]=-1
    data=pd.DataFrame(X,columns=rng.choice(10000000,X.shape[1],replace=False))
    labels=pd.Series(y)
    got=score_all(data,labels)
    counts=np.array([[np.bincount(v[v>=0],minlength=3) for v in [z[y==i] for i in range(len(sizes))]] for z in X.T])
    lookup=old.DistanceLookup(np.array(sizes),90,.5)
    arch=old.score(counts,data.columns.to_numpy(),lookup)
    ref=pd.DataFrame([read_one(z,y,r) for z,r in zip(X.T,data.columns)])
    swapped=score_all(data.where(data<0,2-data),labels)
    results=[]
    for key in RANKS:
        v=got[key].to_numpy()
        def delta(q):
            q=np.asarray(q)
            mask=np.isfinite(q)&np.isfinite(v)
            return np.max(np.abs(v[mask]-q[mask]),initial=0),int((~np.isclose(v,q,atol=2e-8,rtol=1e-10,equal_nan=True)).sum())
        a=ordered(got,key).row_index.to_numpy()
        b=old.merge(None,data.columns.to_numpy(),arch[key],len(data.columns))[0]
        results.append([len(sizes),key,len(v),np.isnan(v).sum(),np.isinf(v).sum(),*delta(ref[key]),*delta(arch[key]),*delta(swapped[key]),np.sum(a!=b)])
    return results

if __name__=='__main__':
    rows=[]
    with np.errstate(all='ignore'),warnings.catch_warnings():
        warnings.simplefilter('ignore',stats.ConstantInputWarning)
        for sizes in ([5,7],[4,6,8,10],[3,4,5,6,7,10]):
            rows+=trial(sizes,981+len(sizes))
    df=pd.DataFrame(rows,columns='K ranking loci nan inf err_ref bad_ref err_archive bad_archive err_flip bad_flip order_changes'.split())
    df.to_csv(out/'ranks.tsv',sep='\t',index=False)
    print(df.max(numeric_only=True))
    print(df[df.filter(regex='bad_|order_').sum(axis=1)>0].to_string(index=False))
