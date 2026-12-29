"""Independent floating-point replication by direct hypergeometric probabilities and minimax LP."""
from scipy.optimize import linprog
import numpy as np,pandas as pd
from scipy.stats import hypergeom
from scipy.sparse import lil_matrix
from itertools import product
def partitions(k,m,seq=(0,)):
    if len(seq)==k:
        if max(seq)+1==m:yield seq
        return
    for j in range(min(m,max(seq)+2)):
        yield from partitions(k,m,seq+(j,))
def solve(P,seq):
    m=max(seq)+1;h=np.arange(P+1)[:,None,None]
    x=np.arange(7)[None,:,None];l=np.arange(13)[None,None,:]
    a=hypergeom.pmf(x,P,h,6)*np.nan_to_num(hypergeom.pmf(l,P-6,h-x,12))
    w=np.einsum('hxl,xm->hml',a,np.eye(m)[list(seq)]).reshape(P+1,-1)
    assert np.allclose(w.sum(1),1)
    # |decision_j - count/12| for each (j,count); minimize the largest expected deviation
    r=13*m;u=np.repeat(np.eye(m),13,axis=0);y=np.tile(np.arange(13)/12,m)
    A=np.vstack([np.c_[u,-np.eye(r),np.zeros(r)],np.c_[-u,-np.eye(r),np.zeros(r)],np.c_[np.zeros((P+1,m)),w,-np.ones(P+1)]])
    res=linprog(np.r_[np.zeros(m+r),1],A,np.r_[y,-y,np.zeros(P+1)],bounds=(0,1),method='highs')
    assert res.success
    return res.fun
if __name__=='__main__':
    t=pd.read_csv('math/finite_signal.csv')
    err=[];count=0
    for rec in t.values:
        p,m=int(rec[0]),int(rec[3]);q={a:solve(p,a) for a in partitions(7,m)}
        count+=len(q)
        err.append(abs(min(q.values())-float(rec[-3])))
        if m==2:err.append(abs(min(v for a,v in q.items() if a==tuple(sorted(a)))-float(rec[-1])))
    print('LPs',count,'max difference',max(err));assert max(err)<2e-7
