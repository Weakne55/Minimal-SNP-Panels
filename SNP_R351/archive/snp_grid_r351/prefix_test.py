import numpy as np
import pipeline as p
def check():
    n=105233; k=5000;rows=np.arange(n)*3+2
    v=np.linspace(.99,.01,n)
    v[100:102]=.98907
    v[k-1:k+1]=(v[k-1]+v[k])/2
    order=p.ranked(rows,v,n)
    r=rows[order[:k]];old=v[order[:k]]
    def test(x,desc,expect):
        audit=[]
        a=np.concatenate([batch for batch,_ in p.tail_batches(rows,x,r,old,desc,audit)])
        b=p.ranked(rows,x,n)
        np.testing.assert_array_equal(a,b[~np.isin(rows[b],r)])
        assert audit[0]['boundary_exchanges']==expect
        assert not np.isin(rows[a],r).any()
    test(v,'exact',0)
    x=v.copy();x[order[101]]+=3e-15;test(x,'permutation',0)
    x[order[k]]+=1e-14;test(x,'boundary',1)
    x[order[10200]]=np.nan;test(x,'undefined-tail',1)
    for j,value in [(1,.01),(k,.999),(k-1,np.nan)]:
        xx=v.copy();xx[order[j]]=value
        try:next(p.tail_batches(rows,xx,r,old,'expected_negative_control',[]))
        except ValueError as err:assert 'score conflict' in str(err)
        else:raise AssertionError('Accepted substantive score difference')
    bad=r.copy();bad[0]=-5
    try:next(p.tail_batches(rows,v,bad,old,'absent',[]))
    except ValueError as e:assert 'outside current S2' in str(e)
    else:raise AssertionError('Accepted absent SNP')
    print('PASS fixed 5000, near-ties, cutoff exchanges, adaptive expansion, rejection tests')
if __name__=='__main__':check()
