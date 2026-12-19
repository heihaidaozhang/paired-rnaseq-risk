"""Conditional bootstrap diagnostics at the actual 48-pair design under the published count generator."""
from pathlib import Path
import numpy as np,pandas as pd
from nb import diff,block,truth
from math import comb
from itertools import product
from score51 import split
def overlap_probability():
    p=np.array([1.]+[0.]*48)
    for _ in range(24):
        q=np.arange(49)/48
        p=p*q+np.r_[0,p[:-1]*(1-q[:-1])]
    return 1-(p@((1-q)**24))
def evaluate(x):
    p,y=block(x)
    return split(p.reshape(-1,4),y.reshape(-1,4))['direct']
def main():
    rows=[];B=99;m=48
    for j,(h,a) in enumerate(product([.1,.65],[.25,.70])):
        g,se=truth(930+j,h,a)
        rng=np.random.default_rng([51,480,j])
        for i in range(300):
            x=diff(rng,m,h,a)
            observed=evaluate(x)[0]
            for rule,ix in [('resample',rng.integers(m,size=(B,m))),('permute',np.argsort(rng.random((B,m)),axis=1))]:
                z=evaluate(x[ix]);lo,hi=np.quantile(z,[.025,.975])
                ok=hi-lo>1.e-10
                rows.append(dict(heterogeneity=h,effect=a,rule=rule,trial=i,reference=g,targetSE=se,original=observed,estimatedMean=z.mean(),resampleSD=z.std(ddof=1),usable=ok,contains=ok and lo<=g<=hi,width=hi-lo,low=lo,high=hi))
        print(j,g,se,flush=True)
    a=pd.DataFrame(rows)
    s=a.groupby(['heterogeneity','effect','rule']).agg(target=('reference','first'),mcSE=('targetSE','first'),archives=('trial','size'),sd=('original','std'),medianResampleSD=('resampleSD','median'),usable=('usable','mean'),coverage=('contains','mean'),width=('width','median')).reset_index()
    s['sharedProbability']=np.where(s.rule=='resample',overlap_probability(),0.)
    s.to_csv('results/coverage51.csv',index=False)
if __name__=='__main__':main()

