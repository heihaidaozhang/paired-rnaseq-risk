"""Post hoc provenance check for the two historical CalQL coefficients.

No optimizer and no validation studies. The decimals in the frozen implementation
are read as binary64, then treated as exact dyadic rationals. The regularizer in
the displayed empirical objective is exactly 1/2000. Numpy loads the two arrays.
All enclosures below use integer or rational arithmetic. See Supplementary Note 2.
"""
from fractions import Fraction as Q
from collections import Counter
from pathlib import Path
import argparse, csv, json, math
from decimal import Decimal, localcontext
import numpy as np

A=Q.from_float(-2.9197880475487454)
B=Q.from_float(.7340060990725358)
LAMBDA=Q(1,2000)
S=10**18
assert 3*S < math.factorial(21)
# Use one denominator before multiplying by each (binary64) z.
D=math.lcm(A.denominator,B.denominator)
A0=A.numerator*(D//A.denominator)
B0=B.numerator*(D//B.denominator)
KS=[(k,k*S) for k in range(20,0,-1)]


def sigmoid_bounds(num,den):
    """Conservative integer enclosures, on scale S, of the sigmoid of num/den."""
    assert den>0 and abs(num)<16*den
    # 0 <= |eta|/16 < 1. Taylor degree 20. The remainder is at most e/21!.
    t=(abs(num)*S)//(16*den)
    a=b=S
    for k,div in KS:
        a=S+(t*a)//div
        b=S+((t+1)*b+div-1)//div
    b+=1
    for _ in range(4):
        a=a*a//S
        b=(b*b+S-1)//S
    # First enclose 1/(1+exp(|eta|)), then use sigmoid symmetry.
    low=S*S//(S+b)
    high=(S*S+S+a-1)//(S+a)
    return (low,high) if num<=0 else (S-high,S-low)


def check_enclosures():
    with localcontext() as ctx:
        ctx.prec=80
        for j in range(-1500,1501):
            lo,hi=sigmoid_bounds(j,100)
            p=Decimal(S)/(1+(-Decimal(j)/100).exp())
            assert lo<=p<=hi and hi-lo<500


def part(z,y):
    # Unweighted sums for one split. No probabilities are estimated or fitted here.
    intercept_lo=intercept_hi=slope_lo=slope_hi=zlo=zhi=curv=0
    margin=S
    a00=a01=a11=0
    ratios=[v.as_integer_ratio() for v in z.tolist()]
    base=max(d for _,d in ratios)
    for (n,d),event in zip(ratios,y.tolist()):
        lo,hi=sigmoid_bounds(A0*d+B0*n,D*d)
        v=min(lo,S-hi)
        assert v>0 and v<=S//2
        margin=min(margin,v)
        # Rational positive semidefinite minorants of the per-row Hessians.
        assert base%d==0
        nz=n*(base//d)
        c=v*(S-v)
        a00+=c
        a01+=c*nz
        a11+=c*nz*nz
        # Upward integer bound on 1/[p(1-p)].
        curv+=1+(S*S-1)//(v*(S-v))
        lo-=event*S
        hi-=event*S
        intercept_lo+=lo
        intercept_hi+=hi
        if n<0:
            lo,hi=hi,lo
        slope_lo+=lo*n//d
        slope_hi+=-((-hi*n)//d)
        zlo+=n*S//d
        zhi+=-((-n*S)//d)
    return (intercept_lo,intercept_hi,slope_lo,slope_hi,zlo,zhi,curv*S,
            Q(a00,S),Q(a01,S*base),Q(a11,S*base**2)),margin


def around(x,direction,places=18):
    # For publication and CSV, decimal endpoints are rounded outwards again.
    y=x*10**places
    v=(y.numerator//y.denominator if direction=='down' else -((-y.numerator)//y.denominator))
    return ('-' if v<0 else '')+str(abs(v)//10**places)+'.'+str(abs(v)%10**places).zfill(places)


def upper_sqrt(q,decimals=24):
    assert q>=0
    scale=10**decimals
    if q==0:return Q(0)
    value=1+math.isqrt((q.numerator*scale*scale-1)//q.denominator)
    assert (value-1)**2<=q*scale*scale<=value**2
    return Q(value,scale)

def local_bounds(g0,g1,mat):
    # M is a rational lower bound for the Hessian at the frozen coefficients.
    M00,M01,M11=mat
    determinant=M00*M11-M01*M01
    assert M00>0 and determinant>0
    def dual_norm_squared(x,y):
        return (M11*x*x-2*M01*x*y+M00*y*y)/determinant
    r2=max(dual_norm_squared(a,b) for a in g0 for b in g1)
    k2=max(dual_norm_squared(1,z) for z in (-12,12))
    assert r2>=0 and k2>0
    local=(16*r2*k2<1)
    # If the local test fails, retain the universal [0,1] probability bound.
    prob=upper_sqrt(r2*k2/4) if local else Q(1)
    return dict(hessian00=around(M00,'down'),hessian01=around(M01,'down'),
                hessian11=around(M11,'down'),hessianDetLower=around(determinant,'down'),
                inverseNormGradientUpper=around(upper_sqrt(r2),'up',24),
                inverseNormDesignUpper=around(upper_sqrt(k2),'up',24),
                localCondition=local,probabilityShiftUpper=around(prob,'up',24),
                brierGainShiftUpper=around(min(Q(2),4*prob),'up',24))

def certify(root):
    check_enclosures()
    with (root/'development_index.csv').open(encoding='utf8',newline='') as f:
        records=list(csv.DictReader(f))
    studies=Counter(r['study'] for r in records)
    assert len(records)==len({(r['study'],r['split']) for r in records})==348
    assert len(studies)==15 and all(k==(12 if name=='GSE144269' else 24) for name,k in studies.items())
    assert set(studies)==set('GSE77314 GSE138485 GSE144269 GSE156451 TCGA-LIHC TCGA-COAD TCGA-LUAD TCGA-BRCA TCGA-KIRC TCGA-THCA TCGA-LUSC TCGA-PRAD TCGA-HNSC TCGA-STAD TCGA-KIRP'.split())
    with np.load(root/'development_scores.npz',allow_pickle=False) as fields:
        assert set(fields)=={'z','y'}
        z,y=fields['z'],fields['y']
    assert z.shape==y.shape==(550561,) and z.dtype==np.float64 and y.dtype==np.uint8
    assert np.isin(y,[0,1]).all() and np.max(np.abs(z))<=12
    state=[Q(0)]*10
    margin=S
    rows=diff=0
    mass=Q(0)
    for r in records:
        m=int(r['sampled'])
        assert int(r['first'])==rows and m==min(int(r['genes']),1600) and int(r['genes'])>=200
        assert 0<=int(r['split'])<=23
        assert int(y[rows:rows+m].sum())==int(r['sampledHits'])
        assert 0<=int(r['archivedHits'])<=int(r['genes'])
        assert 0<=int(r['rebuiltHits'])<=int(r['genes'])
        diff+=int(r['archivedHits']!=r['rebuiltHits'])
        w=Q(1,15*studies[r['study']]*m)
        assert abs(w*m-Q(r['weight']))<Q(1,10**13)
        mass+=w*m
        tt,v=part(z[rows:rows+m],y[rows:rows+m])
        margin=min(margin,v)
        # part() already includes the three unweighted Hessian entries.
        assert len(tt)==len(state)==10
        state=[old+item*w/S for old,item in zip(state,tt)]
        rows+=m
    assert rows==len(z) and mass==1
    l0,h0,l1,h1,zlo,zhi,C,M00,M01,M11=state
    M11+=2*LAMBDA
    l1+=2*LAMBDA*B
    h1+=2*LAMBDA*B
    assert -12<=zlo<=zhi<=12 and l0<=h0 and l1<=h1
    r0=max(abs(l0),abs(h0))
    r1=max(abs(l1),abs(h1))
    assert r0<Q(margin,S), 'Dual weights may be infeasible. No bound is claimed.'
    cross=[x*t for x in (l0,h0) for t in (zlo,zhi)]
    slope=max(abs(l1-max(cross)),abs(h1-min(cross)))
    gap=r0*r0*C+slope*slope/(4*LAMBDA)
    return dict(studies=len(studies),splits=len(records),sampledOccurrences=rows,hitTotalMismatches=diff,
                gradInterceptLower=around(l0,'down'),gradInterceptUpper=around(h0,'up'),
                gradSlopeLower=around(l1,'down'),gradSlopeUpper=around(h1,'up'),
                marginLower=around(Q(margin,S),'down'),weightedReciprocalUpper=around(C,'up'),
                adjustedSlopeMagnitudeUpper=around(slope,'up'),objectiveGapUpper=around(gap,'up',24),
                insideHistoricalCheck=r0*r0+r1*r1<Q(1,10**10),
                **local_bounds((l0,h0),(l1,h1),(M00,M01,M11)))


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--input',default='payload',type=Path)
    cli.add_argument('--output',type=Path,help='Optional csv path.')
    args=cli.parse_args()
    if not __debug__:raise SystemExit('Enable Python assertions.')
    d=certify(args.input)
    print(json.dumps(d,indent=2))
    if args.output:
        with args.output.open('w',encoding='utf8',newline='') as f:
            w=csv.DictWriter(f,list(d),lineterminator='\n')
            w.writeheader()
            w.writerow(d)
