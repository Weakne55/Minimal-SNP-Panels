#!/usr/bin/env python3
"""Independent numerical reference and integration tests; production untouched."""
import itertools, tempfile, shutil
from pathlib import Path
import numpy as np
import pandas as pd
import h5py
from scipy import stats
from scipy.special import rel_entr
from scipy.optimize import minimize_scalar
from scipy.spatial.distance import jensenshannon
from sklearn.metrics import normalized_mutual_info_score
from reference_rank import pair_distances, probabilities, wc_fst, hudson_components, DistanceLookup, DIST_NAMES
from ranking import score,merge
import engine as e
import grid
from verify import check_result
from ranking import random_scores

def close(a,b,rtol=1e-8,atol=1e-9):
    np.testing.assert_allclose(a,b,rtol=rtol,atol=atol,equal_nan=True)

def numerical():
    rng=np.random.default_rng(42)
    rows=np.arange(100000)
    streams=[random_scores(rows,k) for k in range(42,47)]
    for i,j in itertools.combinations(range(5),2):
        assert not np.array_equal(streams[i][j-i:],streams[j][:i-j])
        assert abs(np.corrcoef(streams[i][j-i:],streams[j][:i-j])[0,1])<.025
    close(streams[0][::3],random_scores(rows[::3],42))
    print("Random stream offset regression PASS")
    # Unequal population sizes, 0/1/2 called dosage, missing values.
    g=rng.integers(0,3,size=(300,25),dtype=np.int8); g[rng.random(g.shape)<.025]=-1
    groups=[np.arange(0,5),np.arange(5,13),np.arange(13,25)]
    c=np.stack([np.stack([(g[:,ix]==v).sum(1) for v in range(3)],1) for ix in groups],1)
    n=c.sum(2); keep=np.all(n*100>=90*np.array([5,8,12]),axis=1)
    c=c[keep]; g=g[keep]
    lookup=DistanceLookup([5,8,12],90,.5)
    sc=score(c,np.arange(len(c)),lookup)
    for i in range(min(25,len(c))):
        x=[g[i,ix][g[i,ix]>=0] for ix in groups]; obs=c[i]; tab=obs[:,obs.sum(0)>0]
        ch=stats.chi2_contingency(tab,correction=False)
        gt=stats.chi2_contingency(tab,correction=False,lambda_='log-likelihood')
        p=np.array([v.mean()/2 for v in x]); d=np.abs(p[:,None]-p[None,:])[np.triu_indices(3,1)]
        for k,r in [('max_delta_AF',d.max()),('mean_pairwise_delta_AF',d.mean()),('min_delta_AF',d.min()),('rms_delta_AF',np.sqrt((d*d).mean())),('af_variance',p.var()),
                    ('chi2',ch.statistic),('g_test',gt.statistic),('cramers_v',np.sqrt(ch.statistic/(obs.sum()*min(2,tab.shape[1]-1)))),
                    ('anova_F',stats.f_oneway(*x).statistic),('kruskal_wallis',stats.kruskal(*x).statistic),('genotype_MI_empirical_prior',gt.statistic/(2*obs.sum()))]:
            close(sc[k][i],r)
        yy=np.repeat(np.arange(3),[len(v) for v in x]); xx=np.concatenate(x)
        close(sc['nmi_symmetric'][i],normalized_mutual_info_score(yy,xx,average_method='geometric'))
        # Raw-score symmetry and allele swap invariance.
        pp=probabilities(obs,.5)
        for rep,dist in zip(['alleles','hwe','emp'],pp):
            vals=[]
            for a,b in itertools.combinations(range(3),2):
                P,Q=dist[a],dist[b]; bc=np.sqrt(P*Q).sum(); kl1=stats.entropy(P,Q); kl2=stats.entropy(Q,P)
                v=[-np.log(bc),np.linalg.norm(np.sqrt(P)-np.sqrt(Q))/np.sqrt(2),np.abs(P-Q).sum()/2,max(kl1,kl2),kl1+kl2,jensenshannon(P,Q)**2,
                   -np.log(minimize_scalar(lambda t:np.sum(P**t*Q**(1-t)),bounds=(0,1),method='bounded').fun),max(np.log(np.sum(P*P/Q)),np.log(np.sum(Q*Q/P)))]
                if rep!='alleles': v.append(stats.wasserstein_distance([0,1,2],[0,1,2],P,Q))
                vals.append(v)
            names=['bhattacharyya','hellinger','tv','kl_max','jeffreys','js','chernoff','renyi2_max']+(['wasserstein'] if rep!='alleles' else [])
            for k,v in zip(names,np.mean(vals,axis=0)): close(sc[k+'_'+rep][i],v,atol=2e-8)
    # External FST implementation, if available (required local check recorded).
    try: import allel
    except ImportError: print('scikit-allel optional reference: unavailable')
    else:
        gt=np.stack([np.where(g>=0,g//2,-1),np.where(g>=0,(g+1)//2,-1)],-1)
        G=allel.GenotypeArray(gt)
        a,b,z=allel.weir_cockerham_fst(G,groups,max_allele=1)
        with np.errstate(divide='ignore',invalid='ignore'): close(wc_fst(c),a.sum(1)/(a+b+z).sum(1))
        ac=c[:,:,1]+2*c[:,:,2]; an=2*c.sum(2); p=ac/an
        for i,j in itertools.combinations(range(3),2):
            a,b=allel.hudson_fst(np.stack([an[:,i]-ac[:,i],ac[:,i]],1),np.stack([an[:,j]-ac[:,j],ac[:,j]],1))
            cr,dr=hudson_components(p,an,i,j); close(a,cr); close(b,dr)
        print('scikit-allel WC/Hudson numerical checks PASS')
    # Fixed difference, undefined same-fixed pair, all identical heterozygotes.
    c0=np.array([[[5,0,0],[0,8,0],[0,0,12]],[[0,5,0],[0,8,0],[0,12,0]],[[5,0,0],[8,0,0],[0,0,12]]])
    s=score(c0,np.arange(3),lookup)
    assert np.isinf(s['anova_F'][0]) and np.isnan(s['anova_F'][1]) and np.isnan(s['kruskal_wallis'][1])
    close(s['fixed_difference_count'][2],2); close(s['wc_pair_mean'][2],1); close(s['hudson_fst_pair_mean'][2],1)
    assert np.isnan(wc_fst(np.array([[[5,0,0],[8,0,0]]]))[0])
    reverse=score(c[:,:,::-1],np.arange(len(c)),lookup)
    for k in sc: close(sc[k],reverse[k],atol=5e-8)
    a=np.array([1.,np.nan,np.inf,1.,-1.,2.]); rr=np.arange(len(a))
    close(merge(None,rr,a,3)[1],[np.inf,2,1])
    t=merge(merge(None,rr[:3],a[:3],3),rr[3:],a[3:],3); close(t[0],merge(None,rr,a,3)[0])
    # LD against exact Pearson, anticorrelation, missingness and constant vectors.
    gt=np.array([[0,1,2,0,1,2],[2,1,0,2,1,0],[0,0,1,1,2,-1],[0,0,0,0,0,0]])
    R=e.corr2(gt,min_overlap=.5); close(R[0,1],1); close(R[0,2],np.corrcoef(gt[0,:5],gt[2,:5])[0,1]**2,atol=1e-6); assert np.isnan(R[0,3])
    close(e.greedy_filter(R,np.arange(4),np.arange(4),.2),[0,2])
    y=np.array(['A','A','A','B','B','B']); Rc=e.corr2(gt,True,y,min_overlap=.5)
    res=gt.astype(float); res[gt<0]=np.nan
    for p in np.unique(y): res[:,y==p]-=np.nanmean(res[:,y==p],axis=1)[:,None]
    ok=np.isfinite(res[0])&np.isfinite(res[2]); close(Rc[0,2],np.corrcoef(res[0,ok],res[2,ok])[0,1]**2,atol=1e-6)
    truth=np.array(['A','A','B','B','C']); pred=np.array(['A','UNASSIGNED','B','A','C'],object); names=np.array(['A','B','C'])
    f=grid.fast_metrics(truth,pred,names); ref=e.metrics(truth,pred,names)
    for k in f: close(f[k],ref[k])
    print('All numerical checks PASS')

def integration():
    rng=np.random.default_rng(123)
    with tempfile.TemporaryDirectory() as td:
        root=Path(td); r=root/'results'/'polar_bear'; c=r/'02_genotypes/s2'; c.mkdir(parents=True); (r/'03_cv_splits').mkdir()
        N=36; M=220; pop=np.repeat(['A','B','C'],12); ids=np.array([f'S{x:02}' for x in range(N)])
        g=rng.integers(0,3,size=(M,N),dtype=np.int8)
        g[:20,pop=='A']=2; g[20:40,pop=='B']=0; g[40:60,pop=='C']=2; g[70,0]=-1
        samples=pd.DataFrame(dict(sample_id=ids,population=pop,matrix_index=np.arange(N),relatedness_group=ids)); samples.to_csv(c/'samples.tsv',sep='\t',index=False)
        outer_te=np.r_[9:12,21:24,33:36]; outer_tr=np.setdiff1d(np.arange(N),outer_te); va=np.r_[6:9,18:21,30:33]; tr=np.setdiff1d(outer_tr,va)
        cv=[]
        for i,role,ix in [(0,'outer_train',outer_tr),(0,'outer_test',outer_te),(1,'inner_train',tr),(1,'inner_validation',va)]:
            for j in ix: cv.append(dict(repeat=1,outer_fold=1,inner_fold=i,role=role,sample_id=ids[j],matrix_index=j,relatedness_group=ids[j],population=pop[j]))
        pd.DataFrame(cv).to_csv(r/'03_cv_splits/cv_splits.tsv',sep='\t',index=False)
        masks=[]; mem=[]; sp=[]
        for name,i,t in [('full',0,np.arange(N)),('r01_o01_i00',0,outer_tr),('r01_o01_i01',1,tr)]:
            q=g[:,t]; n=(q>=0).sum(1); ac=np.maximum(q,0).sum(1); mask=(n*100>=95*len(t))&(np.minimum(ac,2*n-ac)>=1)
            for p in np.unique(pop):
                j=(pop[t]==p); mask&=((q[:,j]>=0).sum(1)*100>=90*j.sum())
            m=np.isin(np.arange(N),t); mem.append(m); masks.append(mask); sp.append(dict(split=name,mask_index=len(mem)-1,repeat=0 if name=='full' else 1,outer_fold=0 if name=='full' else 1,inner_fold=i,n_train=len(t),n_S2=mask.sum()))
        pd.DataFrame(sp).to_csv(c/'splits.tsv',sep='\t',index=False); (c/'DONE').write_text('FULL\n')
        with h5py.File(c/'genotypes.h5','w') as h:
            h.create_dataset('gt',data=g,chunks=(32,N)); h['sample_ids']=ids.astype('S'); h['train_membership']=np.stack(mem,1); h['s2_mask']=np.packbits(np.stack(masks,1),axis=1,bitorder='little')
            h['chrom_code']=np.arange(M)%3; h['chrom_names']=np.array(['1','2','3'],dtype='S'); h['pos']=np.arange(M)*100000; h['ref']=np.full(M,b'A'); h['alt']=np.full(M,b'G')
        d=e.Data(root,'polar_bear','r01_o01_i01')
        grid.rank(d); grid.prepare_ld(d); original=grid.load_rank(d); original_ld={m:grid.panel_set(d,m) for m in grid.MODES}
        # Recompute after changing held-out genotypes (including outer test).
        w=d.cache/'genotypes.h5'; d.close()
        with h5py.File(w,'r+') as h:
            v=h['gt'][:]; held=np.setdiff1d(np.arange(N),tr); v[:,held]=(np.maximum(v[:,held],0)+1)%3; h['gt'][:]=v
        shutil.rmtree(r/'08_validation'/grid.RUN)
        d=e.Data(root,'polar_bear','r01_o01_i01')
        grid.rank(d); grid.prepare_ld(d); after=grid.load_rank(d)
        for k in original: close(original[k][0],after[k][0]); close(original[k][1],after[k][1])
        for m in grid.MODES:
            for k,v in grid.panel_set(d,m).items(): close(v,original_ld[m][k])
        for mode in ['none','global05']:
            panels=grid.panel_set(d,mode); panels={k:panels[k] for k in ['random','max_delta_AF','bhattacharyya_hwe']}
            for panel in panels.values():
                if len(panel):
                    gg=d.take('gt',panel[:min(7,len(panel))]); sz=[1,min(len(gg),7)]
                    for c0 in ['hwe','empirical','hwe_shrink']:
                        for s,pred in grid.likelihood_curve(d,gg,c0,sz):
                            np.testing.assert_array_equal(pred,e.predict(d,gg,c0,s))
            folder=grid.workdir(d)/'test'/mode
            grid.save_eval(d,folder,panels,mode,pilot=True)
            f=pd.read_csv(folder/'metrics.tsv.gz',sep='\t'); assert not f.duplicated(grid.KEY).any()
            with np.load(folder/'predictions.npz',allow_pickle=False) as z:
                assert len(f)==len(z['predictions']) and len(z['truth'])==len(d.val)
                for i,row in f.iterrows():
                    if row.status in ('ok','nonconverged'):
                        pp=np.append(d.names,'UNASSIGNED')[z['predictions'][i]]
                        close(grid.fast_metrics(d.pops[d.val],pp,d.names)['balanced_accuracy'],row.balanced_accuracy)
            grid.save_eval(d,folder,panels,mode,pilot=True) # verified idempotence
            check_result(d,folder)
            if mode=='none':
                file=folder/'predictions.npz'
                import json
                with np.load(file,allow_pickle=False) as z: content=dict(z)
                content['eval_ids']=content['eval_ids'][::-1]
                np.savez_compressed(file,**content)
                meta=folder/'parameters.json'; data=json.loads(meta.read_text())
                data['checksums'][file.name]=grid.sha(file); meta.write_text(json.dumps(data))
                try: check_result(d,folder)
                except ValueError as ex: assert 'Evaluation ID' in str(ex)
                else: raise AssertionError("Wrong validation IDs accepted")
                print("Swapped ID regression PASS")
        d.close()
    print('Synthetic HDF5 → rank → LD → classifier → predictions/metrics + held-out invariance PASS')

if __name__=='__main__': numerical(); integration()

if __name__=='__main__':
    assert len(grid.CLASSES)==15 and len(grid.RANKS)==61 and max(grid.SIZES)==1000
