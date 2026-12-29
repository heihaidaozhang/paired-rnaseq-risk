"""Independent exact ATG checks. Python >=3.9, no external dependencies."""
import csv
from functools import lru_cache
from fractions import Fraction as F
from itertools import product
from pathlib import Path

# Recompute the two Bayes losses on a rational grid and optimize by subset DP.
# For each pool of N equally weighted outcomes the tied minimizer on either
# side of 1/2 solves 2N*s = integer, or lies at a knot of the absolute loss.
counts = [(6,0,0,4),(5,1,1,3),(2,4,4,0),(0,4,4,2),(3,1,1,5),(4,0,0,6)]
@lru_cache(None)
def block(mask,tied):
    a,b,c,d = [sum(v for i,v in enumerate(col) if mask>>i & 1)
               for col in zip(*counts)]
    assert b == c
    n = a+b+c+d
    grid = range(2*n+1)
    # Scalar s = j/(2n). Both losses summed over the block in units 1/(2n)^2.
    def sq(j): return (a+b)*j*j + (d+c)*(2*n-j)**2
    def ab(j): return 2*n*(a*j + (b+c)*abs(n-j) + d*(2*n-j))
    loss = (min(sq(j)+ab(j) for j in grid) if tied else
            min(map(sq,grid))+min(map(ab,grid)))
    return F(loss,60*(2*n)**2)

@lru_cache(None)
def best(mask,r,tied):
    if not mask: return F(0)
    if r==1: return block(mask,tied)
    return min(block(s,tied)+best(mask^s,r-1,tied)
               for s in range(1,mask+1) if s & mask == s and s & (mask & -mask))

ref = Path(__file__).resolve().parents[1]/'atg'/'rank_checks.csv'
with ref.open(encoding='utf8') as f:
    rows = list(csv.DictReader(f))
assert len(rows)==12
for v in rows:
    t = v['mode']=='tied'
    r = int(v['rank'])
    d = best(63,r,t)-best(63,6,t)
    assert d==F(v['min_partition'])
    if r==1: assert v['min_at_overlap_quarter']=='infeasible'
    else: assert 4*F(v['min_at_overlap_quarter'])==3*d+best(63,1,t)-best(63,6,t)
print('Subset DP: 12 rank budgets and 10 feasible overlap values match.')

# Exhaust every 3-by-3 channel on a 1/4-grid, allowing inactive outputs.
# Rows sum to the same positive integer. Rank is affine dimension plus one.
def rank(k):
    a,b,c=k
    if a==b==c: return 1
    det=(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
    return 3 if det else 2

@lru_cache(None)
def loss(zero,one,tied):
    if zero+one==0: return F(0)
    u=F(one,zero+one)
    if tied:
        q=max(F(0),min(F(1),2*u-F(1,2)))
        return zero*(q*q+q)+one*((1-q)**2+1-q)
    return zero*u+min(zero,one)

def risk(k,tied):
    # Prior (1,2,3)/6, deterministic Y=(0,0,1), lambda=1.
    return sum(loss(a+2*b,3*c,tied) for a,b,c in zip(*k))/(6*sum(k[0]))

grid=[row for row in product(range(5),repeat=3) if sum(row)==4]
nonconstant=interior=positive=0
for k in product(grid,repeat=3):
    m=tuple(map(min,zip(*k)))
    a=F(sum(m),4)
    assert (rank(k)==1)==(a==1)
    if a==1: continue
    nonconstant+=1
    rem=tuple(tuple(x-y for x,y in zip(row,m)) for row in k)
    assert rank(rem)==rank(k) and sum(map(min,zip(*rem)))==0
    interior+=int(a>0)
    positive+=int(min(m)>0)
    for tied in (True,False):
        val=risk(k,tied)
        after=risk(rem,tied)
        assert val>=a*F(3,4)+(1-a)*after
        if a and val<F(3,4): assert after<val
        if min(m)>0: assert val>a*F(3,4)
print('3x3 channels:',len(grid)**3,'nonconstant:',nonconstant,
      'interior coefficient:',interior,'positive nonconstant:',positive)

# Four equiprobable inputs. Classes A,A,B,B with the separate-report laws
# described in atg/README.md. For fixed count, use uniform placement.
# Both classes have identical vector means, so only absolute error changes.
def excess(k):
    ret=F(0)
    for a,b,c,d in zip(*k):
        w=(c+d,2*(a+b),0,2*(c+d),a+b)
        ret+=min(sum(abs(i-j)*v for i,v in enumerate(w)) for j in range(5))
    return F(ret,4*3*4*sum(k[0]))-F(1,4)
p,q=(3,1),(1,3)
assert excess([p,p,q,q])==F(1,24)
assert excess([p,q,p,q])==F(1,12)
print('Strictly positive, rank 2, alpha=1/2, separate: optimum 1/24, other 1/12.')
