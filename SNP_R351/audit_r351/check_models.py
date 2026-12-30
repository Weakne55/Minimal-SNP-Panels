"""Model audit on controlled genotype matrices. From the project root run python audit/check_models.py."""
from pathlib import Path
import sys, warnings
from types import SimpleNamespace
import numpy as np,pandas as pd
from scipy.stats import binom
from sklearn.linear_model import LogisticRegression,RidgeClassifier
from sklearn.svm import SVC, LinearSVC
from sklearn.neighbors import KNeighborsClassifier
from sklearn.naive_bayes import GaussianNB
from sklearn.ensemble import ExtraTreesClassifier,RandomForestClassifier
from catboost import CatBoostClassifier
from lightgbm import LGBMClassifier
from xgboost import XGBClassifier
sys.path.insert(0,str(Path.cwd()))
from src.classifiers import predict
from src.config import MODELS
sys.path.insert(0,str(Path('archive/snp_grid_r351').resolve()))
import pipeline, pilot
out=Path(__file__).resolve().parent

def manual(m,train,test,Y):
    labels,code,count=np.unique(Y,return_inverse=True,return_counts=True)
    k=len(labels)
    if m in ['hwe','hwe_shrink','empirical']:
        scores=np.zeros((len(test),k))
        for j in range(train.shape[1]):
            col=train[:,j]
            pooled=(col[col>=0].sum()+.5)/(2*sum(col>=0)+1)
            for i,lbl in enumerate(labels):
                z=col[(Y==lbl)&(col>=0)]
                f=(z.sum()+.5)/(2*len(z)+1)
                if m=='hwe_shrink':
                    w=(2*len(z)+1)/(2*len(z)+11)
                    f=w*f+(1-w)*pooled
                prob=binom.pmf(range(3),2,f) if m!='empirical' else (np.bincount(z,minlength=3)+.5)/(len(z)+1.5)
                for b,g in enumerate(test[:,j]):
                    if g>=0:scores[b,i]+=np.log(prob[g])
        top=np.sort(scores,axis=1)
        return np.where(top[:,-1]-top[:,-2]<=1e-10,'UNASSIGNED',labels[scores.argmax(1)])
    means=np.array([v[v>=0].mean() for v in train.T])
    X,Z=[np.where(a==-1,means,a).astype('f4') for a in (train,test)]
    weights=len(Y)/(k*count[code])
    if m=='centroid':
        mids=np.array([X[Y==v].astype(float).mean(0) for v in labels])
        pred=np.array([np.argmin([np.linalg.norm(row-m) for m in mids]) for row in Z])
    elif m=='ridge':
        # centered weighted least squares with unpenalized intercept
        A=np.column_stack([np.ones(len(X)),X])
        B=2*np.eye(k)[code]-1
        D=np.diag([0]+[1]*X.shape[1])
        W=A.T*weights
        pred=(np.column_stack([np.ones(len(Z)),Z])@np.linalg.solve(W@A+D,W@B)).argmax(1)
    elif m=='gaussian_nb':
        eps=1e-8*np.var(X,axis=0).max()
        score=[]
        for i in range(k):
            V=X[code==i]; var=V.var(0).astype(float)+eps
            score.append(-.5*np.sum(np.log(var)+(Z.astype(float)-V.mean(0))**2/var,1))
        pred=np.argmax(score,axis=0)
    else:
        factory={
          'lr_l2':lambda:LogisticRegression(C=1,solver='lbfgs',max_iter=1000,random_state=42),
          'svm':lambda:LinearSVC(C=.1,max_iter=100000,dual=True,random_state=42,loss='squared_hinge'),
          'rbf':lambda:SVC(C=1,kernel='rbf',gamma='scale',class_weight='balanced'),
          'knn':lambda:KNeighborsClassifier(n_neighbors=3,p=2,weights='uniform'),
          'rf':lambda:RandomForestClassifier(n_estimators=100,random_state=42,n_jobs=1,bootstrap=True,max_features='sqrt',class_weight='balanced'),
          'extra':lambda:ExtraTreesClassifier(n_estimators=100,random_state=42,n_jobs=1,bootstrap=False,max_features='sqrt',class_weight='balanced'),
          'xgboost':lambda:XGBClassifier(n_estimators=100,random_state=42,n_jobs=1,max_depth=3,tree_method='hist',eval_metric='mlogloss',learning_rate=.1),
          'catboost':lambda:CatBoostClassifier(iterations=100,depth=4,learning_rate=.1,loss_function='MultiClass',random_seed=42,thread_count=1,verbose=False,allow_writing_files=False),
          'lightgbm':lambda:LGBMClassifier(n_estimators=100,max_depth=3,num_leaves=7,min_child_samples=3,n_jobs=1,random_state=42,learning_rate=.1,verbosity=-1)}
        opts={'sample_weight':weights} if m in ('svm','lr_l2','catboost','lightgbm','xgboost') else {}
        model=factory[m]().fit(X,code,**opts)
        pred=np.ravel(model.predict(Z)).astype(int)
    return np.where((test<0).all(1),'UNASSIGNED',labels[pred])

def test(k,n,seed):
    rng=np.random.default_rng(seed)
    y=np.repeat(list('ABCDEFG')[:k],np.arange(k)+7)
    f=rng.uniform(.08,.92,(k,n))
    x=rng.binomial(2,f[np.unique(y,return_inverse=True)[1]]).astype('i1')
    z=rng.binomial(2,f[rng.integers(k,size=16)]).astype('i1')
    x[0,::4]=-1
    z[1,::2]=-1; z[-1]=-1
    data=pd.DataFrame(np.vstack([x,z]))
    d=SimpleNamespace(names=np.unique(y),y=y,train=np.arange(len(y)),val=np.arange(len(y),len(data)),pilot=pilot)
    train=data.iloc[:len(y)]; test=data.iloc[len(y):]
    for m in MODELS:
        def score(X,T,y):return predict(m,X,pd.Series(y,index=X.index),T).to_numpy()
        v=score(train,test,y)
        if m in ['hwe','hwe_shrink','empirical']:
            a=dict(pipeline.g.likelihood_curve(d,data.values.T,m,[n]))[n]
        else:
            a=pipeline.train(d,data.values.T,m,n)
        assert a is not None
        b=manual(m,x,z,y)
        assert v[-1]=='UNASSIGNED'
        swap=score(train.iloc[:,::-1],test.iloc[:,::-1],y)
        flip=score(train.where(train<0,2-train),test.where(test<0,2-test),y)
        reverse=score(train.iloc[::-1],test,y[::-1])
        yield [k,n,m,len(v),sum(v!=a),sum(v!=b),sum(v!=swap),sum(v!=flip),sum(v!=reverse),sum(v=='UNASSIGNED')]
if __name__=='__main__':
    rows=[]
    for k in (4,6):
        for n in (1,5,40):
            print(k,n,flush=True)
            rows.extend(test(k,n,101*k+n))
    table=pd.DataFrame(rows,columns='K size model predictions archive_diff reference_diff snp_order_diff allele_flip_diff training_order_diff unassigned'.split())
    table.to_csv(out/'models.tsv',sep='\t',index=False)
    print(table.groupby('model').sum().to_string())
