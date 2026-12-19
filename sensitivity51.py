from pathlib import Path as P
import numpy as np,pandas as pd
from scipy.special import logit,expit
from score51 import split,vec,save
from itertools import combinations
def surface(x):
    f=x.query("role=='fresh' and selection==.05 and rows>0")
    rows=[]
    for (e,b),g in f.groupby(['study','validation']):
        p=vec(g,'p');y=vec(g,'y')
        for delta in np.linspace(-3,3,25):
            for beta in np.linspace(.25,2,15):
                pr=expit(logit(p)*beta+delta)
                u=split(pr,y)
                rows.append(dict(study=e,validation=b,intercept=delta,slope=beta,eligible=len(g),gain=u['direct'].mean(),meanBias=u['meanBias'].mean(),wins=sum(u['direct']>1.e-14)))
    save(pd.DataFrame(rows),'surface')
def main():
    a=pd.read_csv('cache/study.csv')
    surface(a)
    fixed=pd.read_csv('cache/fixed.csv').query('study==154200')
    x=pd.read_csv('cache/replacement.csv')
    origin=split(vec(fixed,'p')[:1],vec(fixed,'y')[:1])['direct'][0]
    s=split(vec(x,'p'),vec(x,'y'))
    b=x[['position','block','inPilot']].copy()
    b['original']=origin;b['gain']=s['direct'];b['change']=b.gain-origin;b['switched']=np.sign(b.gain)!=np.sign(origin)
    save(b,'replacement')
    # Enumerate every four-block subset of each validation partition. Conditional resplitting only.
    r=[]
    for z in fixed.itertuples():
        i=np.array(list(combinations(range(z.m),4)))
        p,y=[np.array([getattr(z,key+str(k)) for k in range(z.m)])[i] for key in 'py']
        g=split(p,y)['direct']
        r.append(dict(draw=z.draw,choices=len(g),gain=g.mean(),median=np.median(g),q025=np.quantile(g,.025),q975=np.quantile(g,.975),winFraction=(g>1e-14).mean()))
    save(pd.DataFrame(r),'disjoint_subsets')
    assert abs(np.mean([a['gain'] for a in r])-.00615427398814685)<1e-12
if __name__=='__main__':main()

