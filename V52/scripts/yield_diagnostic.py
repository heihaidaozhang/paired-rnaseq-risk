"""Post-result sensitivity of two fixed Brier comparisons to the event count.
Optimize over *shared* binary response vectors, with no change of prediction rules.
"""
from itertools import product
from secondary import read, groups
from score import persist, TOL
from atopic import ad
import numpy as np
import pandas as pd


def limits(p, c):
    n, m = p.shape
    assert c.shape == (n,)
    b = np.mean(c**2) - np.mean(p**2)
    delta = (p.mean(axis=0) - c.mean()) * (2/m)
    order = np.argsort(delta, kind='stable')
    low = b + np.r_[0, np.cumsum(delta[order])]
    high = b + np.r_[0, np.cumsum(delta[order[::-1]])]
    return low, high, order, delta, b


def compare(p, c, y):
    return ((c[:,None]-y)**2-(p-y)**2).mean()


def check():
    for seed in [44,45,46]:
        rng = np.random.default_rng(seed)
        for m in range(1,10):
            p = rng.integers(0,10,(4,m))/9
            for c in [p.mean(axis=1),rng.uniform(size=4)]:
                a,b,_,_,_ = limits(p,c)
                lo,hi = np.full(m+1,2.),np.full(m+1,-2.)
                for t in product([0,1],repeat=m):
                    g = compare(p,c,np.asarray(t))
                    lo[sum(t)]=min(g,lo[sum(t)])
                    hi[sum(t)]=max(g,hi[sum(t)])
                assert np.max(np.abs(lo-a))<1e-13 and np.max(np.abs(hi-b))<1e-13


def calculate():
    check()
    source = pd.read_csv('results/transfer_summary.csv',float_precision='round_trip')
    allrows = []
    summary = []
    for e,view in groups+[(e,'followup') for e in ad]:
        f,s,ix,lab = read(e)
        p = f[:,ix]
        n,m = p.shape
        r = s[:,ix].mean(axis=1)
        k = lab.shape[1]
        row = source[(source.study==int(e[:6])) & (source.view==view)].iloc[0]
        assert (n,m,k)==(14,row.mapped,row.panels)
        for comp,c in [('own',p.mean(axis=1)),('history',(r.sum()-r)/(len(r)-1))]:
            key = dict(study=int(e[:6]),view=view,benchmark=comp,mapped=m,panels=k)
            lo,hi,order,weight,base = limits(p,c)
            possible = np.flatnonzero(hi>TOL)
            if len(possible):
                assert len(possible)==possible[-1]-possible[0]+1
            draws = []
            for j,Y in enumerate(lab):
                batch = []
                for u,y in enumerate(Y):
                    count = int(y.sum())
                    obs = compare(p,c,y)
                    assert abs(obs-base-weight@y)<1e-13
                    assert lo[count]-1e-13<=obs<=hi[count]+1e-13
                    swapped = np.zeros(m)
                    swapped[order[:count]]=1.
                    assert abs(compare(p,c,swapped)-lo[count])<1e-13
                    swapped.fill(0)
                    swapped[order[::-1][:count]]=1.
                    assert abs(compare(p,c,swapped)-hi[count])<1e-13
                    batch.append([count,obs,lo[count],hi[count]])
                    allrows.append(dict(**key,draw=j+1,panel=u+1,events=count,observedGain=obs,
                             lowerLimit=lo[count],upperLimit=hi[count],cannotWin=bool(hi[count]<=TOL)))
                draws.append(np.mean(batch,axis=0))
            A=np.array(draws)
            assert abs(A[0,1]-(row.gainBrier if comp=='own' else row.histGain))<1e-13
            summary.append(dict(**key,intercept=base,
                    smallestWinCount=possible[0] if len(possible) else np.nan,
                    largestWinCount=possible[-1] if len(possible) else np.nan,
                    firstRate=A[0,0]/m,firstGain=A[0,1],lowerLimit=A[0,2],upperLimit=A[0,3],
                    upperMin=A[:,3].min(),upperMax=A[:,3].max(),
                    cannotWinDraws=int(sum(A[:,3]<=TOL)),mustWinDraws=int(sum(A[:,2]>TOL)),
                    outcomeWins=int(sum(A[:,1]>TOL))))
    a,b = pd.DataFrame(allrows),pd.DataFrame(summary)
    assert len(a)==624 and len(b)==16
    persist(a,'yield_panels')
    persist(b,'yield_summary')
    print(b[['study','view','benchmark','smallestWinCount','largestWinCount','firstRate','firstGain','upperLimit','cannotWinDraws','outcomeWins']].round(5).to_string(index=False))

if __name__=='__main__':calculate()
