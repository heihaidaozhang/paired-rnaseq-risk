"""Standalone exact-arithmetic tests. No study data or production imports."""
from itertools import product
from collections import defaultdict
from fractions import Fraction as F
import json


def exact_envelopes(n, j, base):
    # Probabilities in units of 1/base. Squared losses are integers with
    # denominator j*n*base**2; absolute rates have denominator j*n*base.
    outcomes = [list() for _ in range(n+1)]
    for y in product((0, 1), repeat=n):
        outcomes[sum(y)].append(y)
    tables = []
    grid = tuple(product(range(base+1), repeat=n))
    for p in product(grid, repeat=j):
        rate = [sum(abs(sum(v)-k*base) for v in p) for k in range(n+1)]
        err = [[sum((z-base*w)**2 for v in p for z,w in zip(v,y))
                for y in outcomes[k]] for k in range(n+1)]
        tables.append((p,rate,err))
    pairs = checks = endpoint_checks = 0
    for p,pr,pe in tables:
        for q,qr,qe in tables:
            pairs += 1
            d = sorted(sum(v[i] for v in q)-sum(v[i] for v in p) for i in range(n))
            a = sum(z*z for v in q for z in v)-sum(z*z for v in p for z in v)
            b = [a-2*base*sum(d[:k]) for k in range(n+1)]
            db = [max(z-w for z,w in zip(u,v)) for u,v in zip(qe,pe)]
            assert db == b
            ar = [z-w for z,w in zip(qr,pr)]
            peak = sum(x<0 for x in d)
            knots = {f(sum(v)) for v in p+q for f in
                     (lambda x: x//base, lambda x: -(-x//base))}
            for low in range(n+1):
                for high in range(low,n+1):
                    checks += 1
                    max_b = max(db[low:high+1])
                    max_a = max(ar[low:high+1])
                    assert max_b == b[min(high,max(low,peak))]
                    assert max_a == max(ar[k] for k in knots|{low,high} if low<=k<=high)
                    if j==1:
                        ep = low if sum(d)>0 else high
                        for tol in (0,1):
                            assert (b[ep]<-tol and ar[ep]<-tol) == (max_b<-tol and max_a<-tol)
                            endpoint_checks += 1
    return dict(genes=n,pilots=j,denominator=base,forecast_pairs=pairs,
                count_intervals_checked=checks,one_endpoint_checks=endpoint_checks)


def projection(v, lo, hi):
    """Exact water filling. Working on arbitrary rational numbers."""
    v = tuple(map(F,v))
    if lo<=sum(v)<=hi:
        return v
    if sum(v)>hi:
        return tuple(1-z for z in projection(tuple(1-x for x in v),len(v)-hi,len(v)-lo))
    active = list(range(len(v)))
    out = [F(1)]*len(v)
    while active:
        c = (lo - (len(v)-len(active)) - sum(v[i] for i in active))/len(active)
        keep = [i for i in active if v[i]+c<=1]
        if len(keep)==len(active):
            for i in active:
                out[i] = v[i]+c
            break
        active = keep
    return tuple(out)


def avg(seq):
    seq = tuple(seq)
    return sum(seq,F(0))/len(seq)


def dist2(u,v):
    return avg((x-y)**2 for x,y in zip(u,v))


def test_projection():
    tested = off = twins = 0
    grid = list(product((F(0),F(1,2),F(1)),repeat=2))
    for p in product(grid,repeat=2):
        p0 = tuple(map(avg,zip(*p)))
        for low in range(3):
            for high in range(low,3):
                q = tuple(projection(v,low,high) for v in p)
                q0 = tuple(map(avg,zip(*q)))
                bopt = projection(p0,low,high)
                floor = avg(dist2(u,v) for u,v in zip(p,q))
                m = avg(abs(avg(u)-avg(v)) for u,v in zip(p,q))
                best = avg(dist2(u,p0) for u in p)+dist2(p0,bopt)
                rate_g = []
                bgains = []
                for y in product((0,1),repeat=2):
                    t = avg(y)
                    miss = max(F(0),F(low,2)-t,t-F(high,2))
                    tested += 1
                    ar = avg(abs(avg(u)-t)-abs(avg(v)-t) for u,v in zip(p,q))
                    br = avg(dist2(u,y)-dist2(v,y) for u,v in zip(p,q))
                    assert br >= floor-2*max(abs(z-w) for z,w in zip(p0,q0))*miss
                    assert ar >= m-2*miss
                    if miss:
                        off += 1
                        continue
                    assert ar == m
                    assert avg(dist2(u,y) for u in p)-dist2(q0,y) == br+avg(dist2(v,q0) for v in q)
                    rate_g.append(avg(abs(avg(u)-t) for u in p)-abs(avg(bopt)-t))
                    bgains.append(avg(dist2(u,y) for u in p)-dist2(bopt,y))
                assert min(bgains)==best
                assert (min(rate_g)==m)==(avg(bopt)==avg(q0))
                twins += 1
    return dict(panel_outcome_tests=tested,off_slab=off,pooled_optima_tests=twins)


def test_frontier():
    # Two opposite pilots on two genes. Verify by a matched primal point
    # and dual witness, plus exhaustive checking of a fine rational grid.
    ys = [(0,0),(0,1),(1,0)]
    z = (F(1,2),)*2
    steps = tests = 0
    for i in range(9):
        tau = F(i,32)
        x = F(1,2)-tau
        qstar = (x,x)
        assert projection(z,2*tau,1-2*tau)==qstar
        upper = F(1,4)-dist2(z,qstar)
        assert min(F(1,2)-dist2(qstar,y) for y in ys)==upper==F(1,4)-tau**2
        for q in product((F(j,32) for j in range(33)),repeat=2):
            gains = [F(1,2)-abs(avg(q)-avg(y)) for y in ys]
            assert (min(gains)>=tau)==(tau<=avg(q)<=x)
            if min(gains)>=tau:
                assert min(F(1,2)-dist2(q,y) for y in ys)<=upper
            tests += 1
        steps += 1
    return dict(frontier_points=steps,frontier_grid_tests=tests)


def test_ranks():
    arrays = strata = 0
    for n in range(2,13):
        invs = defaultdict(set)
        for y in product((0,1),repeat=n):
            k = sum(y)
            if k in (0,n):
                continue
            arrays += 1
            d = sum(z<w for i,z in enumerate(y) for w in y[i+1:])
            for r in range(1,n+1):
                invs[k,r,sum(y[:r])].add(d)
        for (k,r,h),values in invs.items():
            mn = (r-h)*(k-h)
            mx = k*(n-k)-h*(n-r-k+h)
            assert values==set(range(mn,mx+1))
            strata += 1
    return dict(binary_rankings=arrays,rank_groups=strata)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O so that assertions execute")
    results = dict(envelopes=[exact_envelopes(n,1,2) for n in range(1,5)]
                             +[exact_envelopes(2,2,2),exact_envelopes(3,2,1)],
                   projection=test_projection(),frontier=test_frontier(),
                   ranks=test_ranks())
    print(json.dumps(results,indent=2))
