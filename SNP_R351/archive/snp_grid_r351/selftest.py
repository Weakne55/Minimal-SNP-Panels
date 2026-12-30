"""End-to-end synthetic compatibility test, using temporary directories only."""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
import pipeline as p,summary,h5py
from pipeline import g,np,pd,Path,tempfile,engine
import shutil, json
def fixture(root):
    rng=np.random.default_rng(28);n=54;m=240
    r=root/'results/polar_bear';c=r/'02_genotypes/s2';c.mkdir(parents=True);(r/'03_cv_splits').mkdir()
    pop=np.repeat(['A','B','C'],18);ids=np.array(['a%03d'%i for i in range(n)])
    gen=rng.integers(0,3,(m,n),dtype=np.int8);gen[:32]=gen[0]
    s=pd.DataFrame(dict(sample_id=ids,matrix_index=np.arange(n),population=pop,relatedness_group=ids))
    p.ts(s,c/'samples.tsv');sp=[];cv=[];masks=[];members=[]
    for rep in (1,2):
        order=np.concatenate([rng.permutation(18) for _ in range(3)])
        for o in (1,2):
            train=(order%2!=o-1)
            for i in range(4):
                t=train if i==0 else train&((order//2)%3!=i-1)
                v=~t if i==0 else train&~t
                for role,ix in [('outer_train' if not i else 'inner_train',t),('outer_test' if not i else 'inner_validation',v)]:
                    for j in np.flatnonzero(ix):cv.append(dict(repeat=rep,outer_fold=o,inner_fold=i,role=role,matrix_index=j,sample_id=ids[j],relatedness_group=ids[j],population=pop[j]))
                ac=gen[:,t].sum(axis=1);mask=(ac>0)&(ac<2*t.sum())
                sp.append(dict(split=f'r{rep:02}_o{o:02}_i{i:02}',mask_index=len(masks),repeat=rep,outer_fold=o,inner_fold=i,n_train=t.sum(),n_S2=mask.sum()))
                masks.append(mask);members.append(t)
    sp=pd.DataFrame(sp);p.ts(sp,c/'splits.tsv');p.ts(pd.DataFrame(cv),r/'03_cv_splits/cv_splits.tsv');(c/'DONE').write_text('FULL\n')
    with h5py.File(c/'genotypes.h5','w') as h:
        h.create_dataset('gt',data=gen,chunks=(32,n));h['sample_ids']=ids.astype('S')
        h['train_membership']=np.stack(members,axis=1);h['s2_mask']=np.packbits(np.stack(masks,axis=1),axis=1,bitorder='little')
        h['chrom_code']=np.arange(m)%2;h['chrom_names']=np.array(['1','2'],dtype='S');h['pos']=np.arange(m)*10
        h['ref']=np.full(m,b'A');h['alt']=np.full(m,b'C')
    return sp

def legacy(d):
    g.rank(d)
    if d.row.inner_fold:
        g.prepare_ld(d)
        for mode in p.L:
            for tier in ['small','large']:
                path=g.workdir(d)/'grid'/mode/tier
                g.save_eval(d,path,g.panel_set(d,mode),mode,tier=tier)
    else:
        r=p.R[1];raw=g.load_rank(d)[r][0];panels={r:raw}
        f,pr=g.evaluate(d,panels,'none',configs={(r,p.C[0],1),(r,p.C[1],p.S[1])})
        with p.stage(g.workdir(d)/'outer',g.signature(d)) as t:
            p.ts(f,t/'metrics.tsv.gz')
            np.savez_compressed(t/'panels.npz',**{r+'__none':raw})
            np.savez_compressed(t/'predictions.npz',predictions=pr,eval_ids=d.samples.sample_id.iloc[d.val].to_numpy(dtype=str),truth=np.searchsorted(d.names,d.pops[d.val]).astype('u1'),classes=d.names,**{k:f[k].to_numpy(dtype=int if k=='panel_size' else str) for k in g.KEY})

def unit():
    rng=np.random.default_rng(19)
    for n in (20,541,1280):
        x=rng.integers(-1,3,(n,35),dtype=np.int8);x[x<0]=1;x[rng.random(x.shape)<.04]=-1;x[1::11]=x[0]
        r=engine.corr2(x);ix=engine.greedy_filter(r,np.zeros(n),np.arange(n),.5,limit=1180)
        a=p.append_ld([],x,np.arange(n),1180)
        np.testing.assert_array_equal(ix,a)
        b=p.append_ld(a[a<110],x,np.arange(110,n),1180);np.testing.assert_array_equal(b,a)
    v=rng.choice([0.,1.,2.,np.nan,np.inf],size=200);ids=np.arange(len(v))
    for k in [2,17,40,190]:
        z=g.merge(None,ids,v,k)[0]
        np.testing.assert_array_equal(z,p.ranked(ids,v,k))
    print('PASS streamed LD including missing genotypes, ties, undefined scores')
def run():
    unit()
    with tempfile.TemporaryDirectory() as td:
        root=Path(td);sp=fixture(root);p.ROOT=summary.ROOT=root
        d=engine.Data(root,'polar_bear',sp.split.iloc[0]);x=d.h['gt'][:15]
        for c in p.C:
            q=p.train(d,x,c,10);assert q is not None and len(q)==len(d.val),c
            np.testing.assert_array_equal(q,g.fit_predict(d,x,c,10))
        print('PASS all 15 classifiers')
        d.close()
        p.R=g.RANKS=['random','mean_pairwise_delta_AF','hellinger_emp','anova_F']
        p.C=g.CLASSES=['svm','hwe_shrink','centroid'];p.S=g.SIZES=[1,5,10,101];g.POOL=101;p.MAX=max(p.S)
        import importlib.util
        path=p.HERE.parent/'snp_grid_r35/pipeline.py'
        spec=importlib.util.spec_from_file_location('oldpipeline',path)
        prior=importlib.util.module_from_spec(spec);spec.loader.exec_module(prior)
        prior.R=p.R;prior.C=p.C;prior.S=p.S;prior.MAX=p.MAX;prior.ROOT=root
        for split in sp.split:
            d=engine.Data(root,'polar_bear',split)
            legacy(d);old=g.workdir(d)
            before={str(q):g.sha(q) for q in old.rglob('*') if q.is_file()}
            if split in set(sp.split.iloc[1:5]):
                prior.prepare(d)
                p.prepare(d)
                prior.fit(d)
                p.fit(d)
                assert p.prep_sig(d)['code']==p.ORIGINAL
            else:
                p.prepare(d);p.fit(d)
            t=p.folder(d)
            q=p.readnp(t/'prepared/panels.npz')
            orig=g.load_rank(d)
            for r in p.R:
                assert np.array_equal(q[p.tag(r,'none')][:101],orig[r][0])
            f=p.read(t/'grid/metrics.tsv.gz')
            assert (f.origin=='r34').sum()==(sum(p.read(a).status.eq('ok').sum() for a in old.glob('grid/*/*/metrics.tsv.gz')) if d.row.inner_fold else 2)
            new=p.readnp(t/'grid/predictions.npz')['predictions']
            for i,row in enumerate(f.itertuples()):
                if row.status!='ok':continue
                z=d.take('gt',q[p.tag(row.ranking,row.ld)][:row.panel_size])
                expected=p.encode(d,g.fit_predict(d,z,row.classifier,row.panel_size))
                np.testing.assert_array_equal(new[i],expected)
            if split==sp.split.iloc[0]:
                # Simulate interruption after all packets but before final commit.
                shutil.rmtree(t/'grid')
                def forbid(*a,**kw):raise RuntimeError('Refitted a completed model')
                oldtrain=p.train;oldcurve=g.likelihood_curve
                p.train=g.likelihood_curve=forbid
                p.fit(d);p.prepare(d);p.fit(d)
                p.train=oldtrain;g.likelihood_curve=oldcurve
                np.testing.assert_array_equal(p.readnp(t/'grid/predictions.npz')['predictions'],new)
            assert before=={str(q):g.sha(q) for q in old.rglob('*') if q.is_file()}
            d.close()
        results=root/'testreport';results.mkdir()
        a=summary.summarize('polar_bear',sp,results,nreps=2,nouter=2)
        assert a['missing_grid_rows']==0,a
        assert a['inner']['valid']==12*len(p.configs()) and a['outer_grid']['valid']==4*len(p.configs())
        assert a['outer_nested']['complete_series']>=1
        # Fail closed after an input change.
        d=engine.Data(root,'polar_bear',sp.split.iloc[0]);q=g.workdir(d)/'rank/rankings.npz'
        with q.open('ab') as stream:stream.write(b'!')
        try:g.load_rank(d)
        except ValueError as e:assert 'Damaged output' in str(e)
        else:raise AssertionError('Damaged cache accepted')
        d.close()
        print('PASS end-to-end R34 reuse, R35 resume without fits, integrity, metrics and nested reports')
if __name__=='__main__':
    from prefix_test import check
    check()
    run()
