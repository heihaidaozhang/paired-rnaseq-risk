"""Retrospective decision experiment with the V52 empirical 13-composition outcome laws."""
import numpy as np,pandas as pd
from pathlib import Path as P
from scipy.stats import hypergeom
from scipy.optimize import minimize_scalar
from functools import lru_cache
from verify_finite import partitions
d=P('base52')
z=pd.read_csv(d/'expected/mix_layout.csv')
with np.load(d/'replay/casemix.npz') as f:
    y=np.array([[f['y'+str(a)] for a in z[z.psoriasis==k].code] for k in range(13)],float)
assert y.shape==(13,24,4504)
rates=y.mean(2).ravel()
X=hypergeom.pmf(np.arange(7)[None,:],21,20-np.arange(13)[:,None],6)
assert np.allclose(X.sum(1),1)
@lru_cache(None)
def group(ix):
    mass=X[:,list(ix)].sum(1)
    prob=mass.mean()
    w=mass/mass.sum()
    u=w@y.mean(1)
    p=w.repeat(24)/24
    r0=(u*(1-u)).mean()
    def losses(shift):
        a=(u+shift).clip(0,1)
        return np.array([r0+np.mean((a-u)**2),p@abs(rates-a.mean())])
    # Convex in the target mean. A root of 2*shift plus a median subgradient finds a tied optimum.
    left,right=-.5,.5
    for _ in range(55):
        v=(left+right)/2
        if 2*v+p@np.sign((u+v).clip(0,1).mean()-rates)>0:right=v
        else:left=v
    tied=losses(v)
    alt=minimize_scalar(lambda x:losses(x).sum(),bounds=(-.5,.5),method='bounded',options={'xatol':1e-13})
    assert abs(tied.sum()-alt.fun)<1e-7
    o=np.argsort(rates)
    t=rates[o][np.searchsorted(p[o].cumsum(),.5)]
    sep=np.array([r0,p@abs(rates-t)])
    assert sep.sum()<=tied.sum()+1e-10
    return prob*np.array([tied,sep])
rows=[]
for j,rule in enumerate(['tied','separate']):
    for r in [1,2,3,4,5,6,7]:
        choices=[]
        for a in partitions(7,r):
            loss=sum(group(tuple(i for i,x in enumerate(a) if x==b))[j] for b in range(r))
            choices.append((loss.sum(),a,*loss))
        l,a,b,m=min(choices)
        if r==1:base=l
        rows.append(dict(rule=rule,rank=r,groups=' '.join(map(str,a)),partitions=len(choices),brier=b,mae=m,joint=l,ordered=min(v[0] for v in choices if list(v[1])==sorted(v[1])),erasure25=.25*base+.75*l if r>1 else np.nan))
o=pd.DataFrame(rows)
o['excess']=o.joint-o.groupby('rule').joint.transform('min')
assert o.partitions.sum()==2*877
P('results').mkdir(exist_ok=True)
o.to_csv('results/compression.csv',index=False,float_format='%.12g',lineterminator='\n')
print(o[o['rank'].isin([1,2,4,7])].round(6).to_string(index=False))
