"""Finite decision and channel checks. Python >=3.9, standard library only."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations,permutations
from pathlib import Path
from csv import DictWriter

root = Path(__file__).resolve().parent
# Equiprobable observation labels. Each row counts outcomes 00, 01, 10, 11.
rows = [(6,0,0,4),(5,1,1,3),(2,4,4,0),(0,4,4,2),(3,1,1,5),(4,0,0,6)]
obs = tuple(range(len(rows)))
n = len(obs)
assert all(sum(w)==10 and w[1]==w[2] for w in rows)
laws = [tuple(Q(v,10) for v in (a,b+c,d)) for a,b,c,d in rows]
rates = (Q(0),Q(1,2),Q(1))
one = Q(1)
def mean(p):
    return sum(x*w for x,w in zip(rates,p))
def mae(p,v):
    return sum(abs(x-v)*w for x,w in zip(rates,p))
def brier(p,t):
    return sum(w*(t*t-2*t*x+x) for x,w in zip(rates,p))
def med(p):
    best=min(mae(p,v) for v in rates)
    pts=[v for v in rates if mae(p,v)==best]
    return min(pts),max(pts)
@lru_cache(None)
def opt(p,mode):
    u = mean(p)
    if mode=='separate':
        a,b = med(p)
        return brier(p,u)+mae(p,a),u,a,b
    # Equal conditional means imply equal optimal vector entries by strict
    # convexity and symmetry. Check vertices and stationary points per piece.
    cand=set(rates)
    for j,(a,b) in enumerate(zip(rates,rates[1:])):
        root=u+Q(1,2)-sum(p[:j+1])
        if a<=root<=b:
            cand.add(root)
    loss,t=min((brier(p,v)+mae(p,v),v) for v in cand)
    return loss,t,t,t
def partitions(ids):
    if not ids:
        yield ()
        return
    x=ids[-1]
    for blocks in partitions(ids[:-1]):
        yield blocks+((x,),)
        for j,b in enumerate(blocks):
            yield blocks[:j]+(b+(x,),)+blocks[j+1:]
def rank(k):
    a=[list(map(Q,t)) for t in k]
    r=0
    for j in range(len(a[0])):
        v=next((i for i in range(r,len(a)) if a[i][j]),None)
        if v is None:
            continue
        a[r],a[v]=a[v],a[r]
        for i in range(r+1,len(a)):
            scale=a[i][j]/a[r][j]
            if scale:
                a[i]=[x-scale*y for x,y in zip(a[i],a[r])]
        r+=1
    return r
def common(k):
    return sum(min(col) for col in zip(*k))
def channel(blocks,noise=Q(0),erase=Q(0)):
    r=len(blocks)
    return [tuple((1-erase)*((1-noise)*int(x in b)+noise/r) for b in blocks)
             + ((erase,) if erase else ()) for x in obs]
def risk(k,mode):
    assert all(sum(row)==1 and min(row)>=0 for row in k)
    total=Q(0)
    for weights in zip(*k):
        s=sum(weights)
        p=tuple(sum(w*l[j] for w,l in zip(weights,laws))/s for j in range(3))
        total+=s*opt(p,mode)[0]/n
    return total-sum(opt(p,mode)[0] for p in laws)/n
def check_pack(mode,S,c):
    for i,j in combinations(S,2):
        # Minimum sum of the two conditional regrets, over the entire action
        # space, equals twice the Bayes risk for the equally weighted mixture.
        mix=tuple((a+b)/2 for a,b in zip(laws[i],laws[j]))
        gap=2*opt(mix,mode)[0]-opt(laws[i],mode)[0]-opt(laws[j],mode)[0]
        assert gap>=2*c
def save(name,data):
    with (root/name).open('w',encoding='utf8',newline='') as f:
        writer=DictWriter(f,fieldnames=data[0])
        writer.writeheader()
        writer.writerows(data)
summary=[]
allp=list(partitions(obs))
assert len(allp)==203
pack={'separate':((0,2,3,5),Q(1,100)), 'tied':((0,1,2,4,5),Q(1,400))}
targets=[]
for j,p in enumerate(laws):
    _,u,a,b=opt(p,'separate')
    targets.append(dict(label='ABCDEF'[j],counts_00_01_10_11=' '.join(map(str,rows[j])),
                   u=str(u),median_left=str(a),median_right=str(b),tied=str(opt(p,'tied')[1])))
save('actions.csv',targets)
for mode,(S,c) in pack.items():
    check_pack(mode,S,c)
    def floor(r):return max(len(S)-r,0)*c/n
    const=risk(channel((obs,)),mode)
    assert const>0
    best={}
    for r in range(1,n+1):
        group=[b for b in allp if len(b)==r]
        raw=[]
        noisy=[]
        for b in group:
            for noise,bag in [(Q(0),raw),(Q(1,8),noisy)]:
                k=channel(b,noise)
                alpha=common(k)
                assert rank(k)==r and alpha==(noise if r>1 else 1)
                value=risk(k,mode)
                assert value>=alpha*const+(1-alpha)*floor(r)
                bag.append((value,b))
        val,blocks=min(raw)
        assert (val==0)==(r>=len(S))
        best[r]=val
        assert r==1 or best[r-1]>=val
        exact=(const+3*val)/4
        assert min(noisy)[0]>=(const+7*val)/8
        summary.append(dict(mode=mode,rank=r,partitions=len(group),packing=str(floor(r)),
                         min_partition=str(val),min_with_uniform_eighth=str(min(noisy)[0]),
                         min_at_overlap_quarter=str(exact) if r>=2 else 'infeasible'))
        if r>=2:
            a=Q(1,4)
            erase=channel(blocks,erase=a)
            assert common(erase)==a and rank(erase)==r and risk(erase,mode)==exact
            prior=const
            for eps in [Q(1,16),Q(1,256),Q(1,4096),Q(1,65536)]:
                pos=channel(blocks,noise=eps,erase=(a-eps)/(1-eps))
                assert min(map(min,pos))>0 and common(pos)==a and rank(pos)==r
                actual=risk(pos,mode)
                assert exact<=actual<=prior and actual<=exact+2*eps
                if mode=='tied':assert exact<actual
                prior=actual
            if r==len(S):
                print(mode,'k',r,'constant gap',const,'erasure gap',exact,'last positive gap',float(prior))
    # Non-deterministic, four active columns, rank three. All 720 row
    # assignments, before and after a uniform perturbation.
    square=[tuple(Q(int(j in (i,(i+1)%4)),2) for j in range(4)) for i in range(4)]
    square.extend([tuple(map(Q,v)) for v in [(Q(1,4),)*4,(Q(1,2),Q(1,4),0,Q(1,4))]])
    for noise in (0,Q(1,4)):
        matrix=[tuple((1-noise)*v+noise/4 for v in row) for row in square]
        assert rank(matrix)==3 and common(matrix)==noise
        for w in permutations(matrix):
            assert risk(w,mode)>=noise*const+(1-noise)*best[3]
save('rank_checks.csv',summary)
# Distinct conditional rate medians, common mean and nonunique marginal
# median. A strictly positive binary channel attains the overlap bound here.
ar=(Q(0),Q(1,4),Q(3,4),Q(1))
p0=(0,Q(2,3),0,Q(1,3))
p1=p0[::-1]
def absrisk(p):
    return min(sum(abs(t-u)*w for u,w in zip(ar,p)) for t in ar)
assert sum(t*w for t,w in zip(ar,p0))==sum(t*w for t,w in zip(ar,p1))==Q(1,2)
def mixed(e):
    return absrisk(tuple((1-e)*x+e*y for x,y in zip(p0,p1)))-absrisk(p0)
for e in [Q(1,10),Q(1,4),Q(2,5)]:
    assert mixed(e)==2*e*mixed(Q(1,2))>0
print('All checks passed.')
