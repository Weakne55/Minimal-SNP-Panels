"""Report complete repeats; nested selection sees only the three matching validation folds."""
import pipeline as p
from pipeline import np,pd,req,KEY,ROOT,g,outer,engine,verify,ts
from collections import Counter
import argparse,json

def choose(inner,keys):
    q=pd.concat([keys,inner[['balanced_accuracy','min_recall']].rename(columns={'balanced_accuracy':'inner_BA','min_recall':'inner_min_recall'})],axis=1)
    q=q.loc[(q.ranking!='random')&q.inner_BA.notna()].copy()
    req(len(q)>0,'No complete inner configurations')
    q=q.sort_values(['inner_BA','inner_min_recall','panel_size','ranking','ld','classifier'],ascending=[False,False,True,True,True,True])
    picks={'BEST':int(q.index[0])}
    for name,(ba,mr) in outer.TARGETS.items():
        f=q[(q.inner_BA>=ba-1e-12)&(q.inner_min_recall>=mr-1e-12)]
        if len(f):picks[name]=int(f[f.panel_size==f.panel_size.min()].index[0])
    for cols,prefix in [(['ld'],'BEST'),(['classifier'],'MODEL'),(['ld','classifier'],'LD'),(['panel_size','classifier'],'SIZE')]:
        for i,v in q.drop_duplicates(cols).iterrows():
            picks['__'.join([prefix]+[str(v[c]) for c in cols])]=int(i)
    targets=outer.targets()
    req(set(picks)<=set(targets),'Unknown strategy')
    return [(name,picks.get(name)) for name in targets]

def combine(parts,names):
    pr=np.concatenate([x for x,y in parts],axis=1)
    y=np.concatenate([y for x,y in parts])
    pr[(pr==255).any(axis=1)]=255
    return p.metrics(pr,y,names)

def write_stats(dst,label,keys,blocks,counts,expected):
    v=pd.concat(blocks,axis=0,ignore_index=True)
    n=len(keys)
    ts(pd.concat([pd.concat([keys]*len(blocks),ignore_index=True),pd.DataFrame({'repeat':np.repeat(np.arange(1,len(blocks)+1),n)}),v],axis=1),dst/(label+'_repeat.tsv.gz'))
    data=np.stack([a.to_numpy(float) for a in blocks])
    out=keys.copy()
    out['n_valid']=counts;out['n_expected']=expected;out['n_repeats']=np.isfinite(data[:,:,0]).sum(axis=0)
    req(np.array_equal(out.n_repeats.values==len(blocks),counts==expected),'Repeat completeness mismatch')
    for j,col in enumerate(v.columns):
        title='BA' if col=='balanced_accuracy' else col
        out[title]=np.mean(data[:,:,j],axis=0)
        out[title+'_sd']=np.std(data[:,:,j],axis=0,ddof=1)
    ts(out,dst/(label+'_summary.tsv.gz'))
    return int((counts==expected).sum())

def summarize(sp,splits,dst,nreps=5,nouter=4):
    keys=pd.DataFrame(p.configs(),columns=KEY)
    levels=['inner','outer_grid','outer_nested']
    tables={a:[] for a in levels}
    counts={a:np.zeros(len(keys) if a!='outer_nested' else len(outer.targets()),int) for a in levels}
    audits=[];choices=[];provenance={};avail=[];groups=None
    for rep in range(1,nreps+1):
        parts={a:[] for a in levels}; inner_ids=[];outer_ids=[]
        for fold in range(1,nouter+1):
            sub=splits[(splits['repeat']==rep)&(splits.outer_fold==fold)]
            req(sorted(sub.inner_fold.tolist())==[0,1,2,3],'Bad folds')
            validation=[];seen=[]
            for row in sub.sort_values('inner_fold',ascending=False).itertuples():
                # Freeze these choices before reading external predictions.
                if row.inner_fold==0:
                    inside=combine(validation,groups);picked=choose(inside,keys)
                d=engine.Data(ROOT,sp,row.split)
                try:
                    if groups is None:groups=d.names.copy()
                    req(np.array_equal(d.names,groups),'Group mismatch')
                    if not row.inner_fold:
                        req(sorted(seen)==sorted(d.samples.sample_id.iloc[d.train].tolist()),'Validation coverage')
                    root=p.folder(d);sig=p.result_sig(d)
                    f,ids,names,y,pr=verify.check_result(d,root/'grid',expected_legacy=sig)
                    req(len(f)==len(keys) and all(np.array_equal(f[c].values,keys[c].values) for c in KEY),'Bad grid order')
                    req(g.check_done(root/'prepared',p.prep_sig(d)),'Missing panels')
                    provenance[row.split]=g.sha(root/'grid/parameters.json')
                    stage='inner' if row.inner_fold else 'outer_grid'
                    counts[stage]+=f.status.eq('ok').to_numpy()
                    parts[stage].append((pr,y))
                    for (src,status),n in f.groupby(['origin','status']).size().items():
                        audits.append([stage,rep,fold,row.split,src,status,n])
                    av=p.read(root/'prepared/availability.tsv')
                    av['split']=row.split;av['stage']=stage;avail.append(av)
                    if row.inner_fold:
                        validation.append((pr,y));seen.extend(ids.tolist());inner_ids.extend(ids.tolist())
                    else:
                        outer_ids.extend(ids.tolist());selected=np.full((len(picked),len(ids)),255,dtype=np.uint8)
                        for j,(name,ix) in enumerate(picked):
                            rec=dict(target=name,repeat=rep,outer_fold=fold,split=row.split,status='inner_target_unmet')
                            if ix is not None:
                                rec.update(keys.iloc[ix].to_dict(),inner_BA=inside.balanced_accuracy.iloc[ix],inner_min_recall=inside.min_recall.iloc[ix],status=f.status.iloc[ix],origin=f.origin.iloc[ix])
                                if rec['status']=='ok':
                                    selected[j]=pr[ix];counts['outer_nested'][j]+=1
                            choices.append(rec)
                        parts['outer_nested'].append((selected,y))
                    cohort=d.samples.sample_id.tolist()
                finally:d.close()
        req(Counter(outer_ids)==Counter(cohort) and Counter(inner_ids)==Counter(cohort*(nouter-1)),'Repeat membership')
        for a in levels:tables[a].append(combine(parts[a],groups))
        print('REPEAT PASS',sp,rep,flush=True)
    audits=pd.DataFrame(audits,columns=['stage','repeat','outer_fold','split','origin','status','n'])
    ts(audits,dst/'audit.tsv');ts(pd.concat(avail),dst/'availability.tsv.gz')
    ts(pd.DataFrame(choices),dst/'outer_nested_choices.tsv.gz')
    totals={}
    for a in levels:
        t=keys if a!='outer_nested' else pd.DataFrame({'target':outer.targets()})
        full=write_stats(dst,a,t,tables[a],counts[a],nreps*nouter*(3 if a=='inner' else 1))
        totals[a]={'complete_series':full,'series':len(t),'valid':int(counts[a].sum()),'expected':int(len(t)*nreps*nouter*(3 if a=='inner' else 1))}
    totals['missing_grid_rows']=int(audits.loc[audits.status!='ok','n'].sum())
    totals['input_hashes']=provenance
    (dst/'coverage.json').write_text(json.dumps(totals,indent=2))
    print(audits.groupby(['stage','origin','status']).n.sum(),flush=True)
    print('Remaining grid rows without predictions:',totals['missing_grid_rows'],flush=True)
    return totals

def main(sp):
    splits=p.split_info(sp)
    path=ROOT/'reports'/p.RUN/sp
    sig=dict(version=p.RUN,sp=sp,code=g.sha(p.HERE/'summary.py'),pipeline=g.sha(p.HERE/'pipeline.py'),grid={s:g.sha(ROOT/'results'/sp/'08_validation'/p.RUN/s/'grid/parameters.json') for s in splits.split})
    with p.lock(path.parent/(sp+'.lock')):
        if g.check_done(path,sig):
            print('SKIP summary',sp);return
        with p.stage(path,sig) as dst:summarize(sp,splits,dst)
if __name__=='__main__':
    arg=argparse.ArgumentParser();arg.add_argument('sp',choices=g.SPECIES);main(arg.parse_args().sp)
