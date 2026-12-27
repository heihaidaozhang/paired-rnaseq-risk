"""Numerical unit tests of the local sensitivity and dual bounds on synthetic examples.
The examples have a prescribed optimum by construction. No optimizer or data files.
"""
import sys,os,math
sys.path.insert(0,'scripts')
import development_certificate as c
from decimal import Decimal,localcontext
from fractions import Fraction as Q
import numpy as np
from scipy.special import expit
c.check_enclosures()
rng=np.random.default_rng(525247)
def F(v):return Q.from_float(float(v))
def dec(q):return Decimal(q.numerator)/Decimal(q.denominator)
for q in [Q(0),Q(1),Q(2),Q(4),Q(1,4),Q(1,20**9),Q(2,10**60),F(.695)]:
    h=c.upper_sqrt(q)
    assert h*h>=q and (h==0 or (h-Q(1,10**24))**2<q)
n=173
z=np.r_[-12.,12.,0.,0.,rng.uniform(-12,12,n-4)]
y=rng.integers(0,2,size=n)
vals,margin=c.part(z,y)
with localcontext() as ctx:
    ctx.prec=80
    x=list(map(Decimal,z.tolist()))
    ps=[1/(1+(-dec(c.A)-dec(c.B)*xi).exp()) for xi in x]
    errors=[p-yi for p,yi in zip(ps,y.tolist())]
    for a,v in zip([0,2,4],[sum(errors),sum(t*s for t,s in zip(x,errors)),sum(x)]):
        assert dec(Q(vals[a],c.S))<=v<=dec(Q(vals[a+1],c.S))
    assert sum(1/p/(1-p) for p in ps)<=dec(Q(vals[6],c.S))
    assert min(min(v,1-v) for v in ps)>=Decimal(margin)/c.S
    for r in range(3):
        true=sum(p*(1-p)*(t**r if r else 1) for p,t in zip(ps,x))
        assert abs(dec(vals[7+r]/c.S)-true)<Decimal("1e-11")
assert c.local_bounds((Q(-1),Q(1)),(Q(0),Q(0)),(Q(1),Q(0),Q(1)))['localCondition'] is False
opt=0;loose=0
for j in range(480):
    # Choose two or more points at nondegenerate spread.
    x=np.r_[-4.,4.,rng.uniform(-6,6,16)]
    w=rng.uniform(.5,1.5,len(x));w=w/sum(w)
    a0,b0=rng.uniform(-2,2),rng.uniform(-.6,.6)
    p0=expit(a0+b0*x)
    ctr=x-w@x
    v=p0+.001*b0*ctr/(w@(ctr**2))
    assert min(v)>0 and max(v)<1
    assert max(abs(w@(v-p0)),abs(w@(x*(v-p0))-.001*b0))<1e-14
    a,b=np.array([a0,b0])+rng.normal(size=2)*10**rng.uniform(-8,-1)
    p=expit(a+b*x)
    g0=w@(p-v);g1=w@(x*(p-v))+.001*b
    P=w*p*(1-p)
    r=c.local_bounds([F(g0)]*2,[F(g1)]*2,[F(k) for k in (np.sum(P),P@x,P@(x*x)+.001)])
    s=np.linspace(-12,12,193)
    if r['localCondition']:opt+=1
    else:loose+=1
    assert np.max(abs(expit(a0+b0*s)-expit(a+b*s)))<=float(r['probabilityShiftUpper'])+1e-13
    L=lambda a,b:w@(np.logaddexp(0,a+b*x)-v*(a+b*x))+.0005*b*b
    q=p-g0
    if min(q)>0 and max(q)<1:
        dual= -(w@(q*np.log(q)+(1-q)*np.log1p(-q)))-(w@(x*(q-v)))**2/.002
        bound=g0*g0*(w@(1/(p*(1-p))))+(g1-g0*(w@x))**2/.002
        assert dual<=L(a0,b0)+1e-12<=L(a,b)+2e-12
        assert L(a,b)-dual<=bound+1e-12
print('PASS enclosure endpoints, group moments, reciprocal, Hessian, exact square-root bounds')
print('PASS 480 planted analytic optima (no fitting)',opt,'local certificates,',loose,'conservative fallback')
