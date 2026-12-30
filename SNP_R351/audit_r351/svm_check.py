"""Check OvR interpretation independently with explicit primal objective."""
from pathlib import Path
import numpy as np,pandas as pd, sklearn
from scipy.optimize import minimize
from sklearn.svm import LinearSVC
rows=[]
for k in (4,6):
    for n in (1,5,40):
        rng=np.random.default_rng(101*k+n)
        y=np.repeat(np.arange(k),np.arange(k)+7)
        f=rng.uniform(.08,.92,(k,n))
        x=rng.binomial(2,f[y]).astype('i1')
        z=rng.binomial(2,f[rng.integers(k,size=16)]).astype('i1')
        x[0,::4]=-1; z[1,::2]=-1;z[-1]=-1
        means=np.array([v[v>=0].mean() for v in x.T])
        X,Z=[np.where(a==-1,means,a).astype('f4') for a in (x,z)]
        fit=LinearSVC(C=.1,max_iter=100000,dual=True,class_weight='balanced',random_state=42).fit(X,y)
        A=np.column_stack([X,np.ones(len(y))]); B=np.column_stack([Z,np.ones(len(Z))])
        W=[]
        for i in range(k):
            sign=np.where(y==i,1.,-1.)
            C=np.where(y==i,.1*len(y)/(k*(y==i).sum()),.1)
            def objective(w):
                h=np.maximum(0,1-sign*(A@w))
                return .5*w@w+C@(h*h),w-2*A.T@(C*h*sign)
            opt=minimize(objective,np.zeros(1+n),method='L-BFGS-B',jac=True,options=dict(ftol=1e-14,gtol=1e-9,maxiter=5000))
            assert opt.success
            W.append(opt.x)
        test=(z>=0).any(1)
        pred=(B@np.array(W).T).argmax(1)
        rows.append((k,n,sklearn.__version__,test.sum(),(pred[test]!=fit.predict(Z)[test]).sum(),np.max(np.abs(np.array(W)-np.column_stack([fit.coef_,fit.intercept_])))))
df=pd.DataFrame(rows,columns=['K','size','sklearn','n_called','diff','max_coef_delta'])
print(df.to_string(index=False))
df.to_csv(Path(__file__).with_name('svm.tsv'),sep='\t',index=False)
