"""Exact checks using standard library arithmetic only. No analysis modules or data files."""
from fractions import Fraction as Q
from itertools import product,combinations
from math import factorial
import csv

def multi(k,w):
    for a in range(k+1):
        for b in range(k-a+1):
            n = a,b,k-a-b
            prob = Q(factorial(k))
            for h,g in zip(n,w):
                prob *= Q(g,sum(w))**h / factorial(h)
            if prob:
                yield n,prob

def budget(k,w,p,y):
    def E(f):
        return sum(Q(a,sum(w))*f(b,c) for a,b,c in zip(w,p,y))
    theta = E(lambda b,c:c)
    R = E(lambda b,c:(b-theta)**2)
    v = E(lambda b,c:(c-theta)**2)
    L = E(lambda b,c:(c-theta)**4+2*((b-theta)**2-R)*(c-theta)**2
          -4*(E(lambda t,z:t)-theta)*(c-theta)**3)-v*v
    C = 8*E(lambda b,c:(b-theta)*(c-theta))*v-2*v*v
    total = raw = mean = mse = adjusted = zero = Q()
    for n,prob in multi(k,w):
        # Sum over ordered pilot and replication categories, omitting self pairs.
        B = sum(n[i]*(n[j]-(i==j))*(p[i]-y[j])**2 for i,j in product(range(3),repeat=2))/(k*(k-1))
        D = sum(n[i]*n[j]*(y[i]-y[j])**2 for i,j in combinations(range(3),2))/(k*(k-1))
        U = B-D
        total += prob
        raw += prob*B
        mean += prob*U
        mse += prob*((B-R)**2-(U-R)**2)
        zero += prob*(R*R-(U-R)**2)
        adjusted += prob*((B-R)**2-(max(0,U)-R)**2)
    assert total==1 and raw==R+v and mean==R
    assert mse==v*v+L/k+C/(k*(k-1)) and adjusted>=mse
    return mse,zero

def deletion(n):
    # Enumerate every binary archive ordering. Each block forecast reads only its first bit.
    m = n//2
    quad = list(combinations(range(m),4))
    def kernel(state):
        p = [t//2 for t in state]
        y = [t//2+t%2 for t in state]  # twice the outcome
        def edge(i,j):
            b = (2*p[i]-y[j])**2+(2*p[j]-y[i])**2
            d = (y[i]-y[j])**2
            return b,d,b-d
        s = 0
        for i,j in combinations(range(4),2):
            z = edge(*sorted(set(range(4))-{i,j}))[2]
            b,d,u = edge(i,j)
            s += (b-z)**2-(u-z)**2
        return Q(s,384)
    cache = {a:kernel(a) for a in combinations_with_replacement4()}
    def run(bits):
        state = [2*i+j for i,j in zip(bits[::2],bits[1::2])]
        values = [cache[tuple(sorted(state[i] for i in f))] for f in quad]
        g = sum(values)/len(quad)
        deleted = [sum(v for v,f in zip(values,quad) if j not in f) for j in range(m)]
        assert sum(deleted)==m*g
        return g,[a for h in deleted for a in [h,h]] + [g]*(n%2)
    # Separate enumeration of complete symmetrizations on eight retained patients.
    full = {s:sum(kernel(tuple(2*i+j for i,j in zip(z[::2],z[1::2])))
                  for z in product(range(2),repeat=8) if sum(z)==s) / choose(8,s) for s in range(9)}
    def T(size,ones):
        return sum(full[h]*choose(ones,h)*choose(size-ones,8-h) for h in range(9))/choose(size,8)
    agg = {}
    for bits in product(range(2),repeat=n):
        t = sum(bits)
        g,d = run(bits)
        for j,b in enumerate(bits):
            key = (t,b,j>=10)
            count,x,y = agg.get(key,(0,0,0))
            agg[key] = (count+1,x+g,y+d[j])
    for (t,b,unused),(count,x,y) in agg.items():
        assert y/count==T(n-1,t-b)
    for t in range(n+1):
        assert sum(x for (s,b,u),(count,x,y) in agg.items() if s==t)==n*choose(n,t)*T(n,t)
    return len(agg)

def choose(n,k):
    return factorial(n)//factorial(k)//factorial(n-k) if 0<=k<=n else 0
def combinations_with_replacement4():
    return (a for a in product(range(4),repeat=4) if list(a)==sorted(a))

if __name__=='__main__':
    rows = []
    for i,(w,p,y) in enumerate([
      ((3,1,0),(51,63,0),(0,16,0)),((4,1,0),(80,80,0),(0,80,0)),
      ((1,2,3),(40,24,57),(35,35,35)),((2,1,1),(0,40,80),(0,40,80)),
      ((8,4,1),(80,45,3),(0,40,80)),((1,9,2),(37,37,37),(0,4,78)),
      ((1,1,1),(20,5,77),(0,13,75)),((100,1,1),(79,3,0),(2,4,80))]):
        last = -2
        for k in [2,3,4,5,6,7,8,9,10,16,24,40]:
            gain,against_zero = budget(k,w,list(map(lambda a:Q(a,80),p)),list(map(lambda a:Q(a,80),y)))
            if i==0: assert (gain>0)==(k not in (3,4))
            if i==1: assert (gain>0)==(k>=10)
            assert against_zero>=last
            last = against_zero
            rows.append([i+1,k,str(gain),str(against_zero)])
    with open('exact_check.csv','w',newline='') as f:
        out = csv.writer(f)
        out.writerow(['law','blocks','gain','againstZero'])
        out.writerows(rows)
    print('PASS',len(rows),'exact budget comparisons and',deletion(10)+deletion(11),'conditional deletion cells')

    q = Q(99,100)
    p = 1-q**12
    gain,_ = budget(2,(99**12,100**12-99**12,0),[Q(19,20)]*3,[Q(),Q(1),Q()])
    assert gain==p*(1-p)*(1-2*p)*(p-Q(7,5))
    beta = q**195
    print('Rare-state example',float(gain),float(beta),float(Q(19,20)-Q(1,20)/beta))
