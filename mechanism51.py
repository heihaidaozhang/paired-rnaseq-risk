"""Exact unbiased degree-four moment decomposition at k=2, including a pure mean-shift term."""
from functools import lru_cache
from itertools import permutations
from collections import defaultdict
import numpy as np,pandas as pd
from pathlib import Path as P
from analysis50 import scores
perm=np.array(list(permutations(range(4))))
# Raw expectations M[a,b] = E(P^a Y^b). Products use distinct indices.
class Poly(dict):
    def __add__(self,o):
        d=defaultdict(int,self)
        for k,v in o.items():d[k]+=v
        return Poly({k:v for k,v in d.items() if v})
    def __sub__(self,o):return self+o*(-1)
    def __mul__(self,o):
        if isinstance(o,int):return Poly({k:v*o for k,v in self.items()})
        d=defaultdict(int)
        for k,v in self.items():
            for l,w in o.items():d[tuple(sorted(k+l))]+=v*w
        return Poly({k:v for k,v in d.items() if v})
    __rmul__=__mul__
    def __pow__(self,k):
        if k==0:return Poly({():1})
        return self*self**(k-1)
def M(a,b):return Poly({((a,b),):1})
def centered(a,b):
    from math import comb
    total=Poly()
    for i in range(a+1):
        for j in range(b+1):
            z=M(i,j) if i+j else Poly({():1})
            total+=z*(M(1,0)**(a-i))*(M(0,1)**(b-j))*((-1)**(a+b-i-j)*comb(a,i)*comb(b,j))
    return total
d=M(1,0)-M(0,1)
v=centered(0,2)
c=centered(1,1)
skew=centered(0,3)
cross=centered(1,2)
parts=dict(variance=(-(1) * (v**2),2),fourth=(centered(0,4),2),
           mixed=(centered(2,2)-centered(2,0)*v,1),
           biasSkew=(-2*d*skew,1),biasDependence=(2*d*cross,1),coupling=(4*c*v,1))
def component(p,y):
    # N four-block samples evaluated in parallel.
    p,y=[np.atleast_2d(a) for a in [p,y]]
    assert p.shape==y.shape and p.shape[1]==4
    @lru_cache(None)
    def monomial(t):
        assert len(t)<=4
        prod=1.
        for j,(a,b) in enumerate(t):
            prod=prod*(p**a*y**b)[:,perm[:,j]]
        return prod.mean(1)
    def val(z):return sum(monomial(t)*w for t,w in z.items())
    a={k:val(poly)/den for k,(poly,den) in parts.items()}
    a['biasTotal']=a['biasSkew']+a['biasDependence']
    a['shiftSlope']=2*val(cross-skew)
    a['intrinsic']=a['variance']+a['fourth']+a['mixed']+a['coupling']
    a['gain']=a['intrinsic']+a['biasTotal']
    return a
def check():
    rng=np.random.default_rng(51)
    p,y=rng.uniform(.1,.9,(2,300,4))
    a=component(p,y);b=component(p+.05,y)
    err=np.max(abs(a['gain']-np.array([scores(i,j)['gain'] for i,j in zip(p,y)])))
    slope=np.max(abs(a['gain']+.05*a['shiftSlope']-b['gain']))
    assert max(err,slope)<1e-12
    print('300 checks direct and shift errors',err,slope)
def exact():
    from fractions import Fraction as F
    from itertools import product
    rows=[]
    for j in range(4):
        P=[F(2+j,10),F(7-j,10),F(4+j,10)]
        Y=[F(0),F(3,10),F(1)]
        W=[F(1,5),F(3,10),F(1,2)]
        def val(z):return sum(w*np.prod([sum(u*(p**a)*(y**b) for u,p,y in zip(W,P,Y)) for a,b in t]) for t,w in z.items())
        theory=sum(val(z)/den for z,den in parts.values())
        theta=sum(a*b for a,b in zip(Y,W))
        R=sum(w*(p-theta)**2 for w,p in zip(W,P))
        direct=F(0)
        for a,b in product(range(3),repeat=2):
            raw=((P[a]-Y[b])**2+(P[b]-Y[a])**2)/2
            U=raw-(Y[a]-Y[b])**2/2
            direct+=W[a]*W[b]*((raw-R)**2-(U-R)**2)
        assert theory==direct
        print('exact',j,str(theory))
if __name__=='__main__':check();exact()


