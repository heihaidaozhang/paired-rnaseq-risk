"""Integer checks for conditional expected score differences and two counterexamples."""
import json
from itertools import product
import numpy as np

def inspect(p,q,Y,w,D):
    # Integer probabilities scaled by D. The same random vector Y feeds both forecasts.
    J,n=p.shape
    M=w.sum()
    k=Y.sum(1)
    full=D*Y[:,None,:]
    sq=((q-full)**2-(p-full)**2).sum((1,2))
    ab=(abs(q.sum(1)-full.sum(2))-abs(p.sum(1)-full.sum(2))).sum(1)
    g=(abs(q.sum(1)-D*np.arange(n+1)[:,None])-abs(p.sum(1)-D*np.arange(n+1)[:,None])).sum(1)
    tails=w@(k[:,None]>=np.arange(1,n+1))
    weighted=(q-p).sum(0)@(w@Y)
    assert M*(q*q-p*p).sum()-2*D*weighted==sq@w
    assert M*g[0]+tails@np.diff(g)==ab@w
    if np.all(q.sum(1)>=p.sum(1)):assert np.all(np.diff(g)<=0)
    return int(sq@w),int(ab@w),int(weighted),tails

def check():
    rng=np.random.default_rng(574762)
    tests=ordered=0
    D=100
    for n in range(1,9):
        Y=np.array(list(product([0,1],repeat=n)),dtype=np.int64)
        for J in [1,3,14]:
            for _ in range(20):
                w=rng.integers(1,31,size=len(Y),dtype=np.int64)
                p,q=rng.integers(0,D+1,size=(2,J,n),dtype=np.int64)
                inspect(p,q,Y,w,D)
                tests+=1
                # The same weights and nested binary sets guarantee tail order.
                # The coordinate order guarantees the weighted probability order.
                p,q=np.minimum(p,q),np.maximum(p,q)
                result=[]
                for j in range(n+1):
                    L=Y.copy()
                    L[:,:j]=1
                    result.append(inspect(p,q,L,w,D))
                    tests+=1
                for a,b in zip(result,result[1:]):
                    assert np.all(a[3]<=b[3]) and a[2]<=b[2]
                    assert a[0]>=b[0] and a[1]>=b[1]
                    ordered+=1
                joint=[j for j,(x,y,*_) in enumerate(result) if max(x,y)<0]
                if joint:
                    first=[next(j for j,r in enumerate(result) if r[i]<0) for i in [0,1]]
                    assert joint==list(range(max(first),n+1))
    # Count dominance alone can give opposite Brier and absolute rate changes.
    p=np.array([[20,20,20]])
    q=np.array([[80,21,21]])
    a,b=[inspect(p,q,np.array([y]),np.array([1]),D) for y in [[1,0,0],[0,1,1]]]
    assert a[0]<0<b[0] and b[1]<a[1]<0 and np.all(a[3]<=b[3])
    # At the same mean count, plug-in absolute error contrasts can change sign.
    # 0.25 on rate 0.0 and 0.75 on rate 0.65 gives mean .4875, plug-in .025,
    # while direct expectation is .25*.60+.75*(-.30) = -.075.
    p,q=[np.full((1,20),v) for v in [20,80]]
    mixture=np.array([[0]*20,[1]*13+[0]*7])
    values=inspect(p,q,mixture,np.array([1,3]),D)
    plug=abs(4*q.sum()-D*39)-abs(4*p.sum()-D*39)
    assert values[1]==-600 and plug==200
    return dict(seed=574762,integer_law_checks=tests,ordered_transitions=ordered,
                count_dominance_only=[[u[0]/30000,u[1]/300] for u in [a,b]],
                random_rate_expected=values[1]/8000,random_rate_plugin=float(plug/8000))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    print(json.dumps(check(),indent=2))
