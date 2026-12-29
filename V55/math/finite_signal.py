"""Exact certificates for finite-pool message-restricted minimax MAE.

Requires Python 3.11, NumPy 1.26.4, SciPy 1.11.4. Run python finite_signal.py
from a writable folder. The solve uses floating point only to propose
certificates. The final comparisons use exact rational arithmetic.
"""
from fractions import Fraction as F
from math import comb, sqrt
from pathlib import Path
from itertools import product
from csv import DictWriter
import numpy as np
from scipy.optimize import linprog

def C(a,b):
    return comb(a,b) if 0 <= b <= a else 0

def law(P,k,n):
    assert k>=1 and n>=2 and P>=k+n
    den=C(P,k)*C(P-k,n)
    # Python integers avoid overflow when multiplied by certificate numerators.
    W=[[[C(h,x)*C(P-h,k-x)*C(h-x,l)*C(P-h-k+x,n-l)
         for l in range(n+1)] for x in range(k+1)] for h in range(P+1)]
    assert all(sum(map(sum,R))==den for R in W)
    for h,x,l in product(range(P+1),range(k+1),range(n+1)):
        assert W[h][x][l]*C(P,h)==C(k,x)*C(n,l)*C(P-k-n,h-x-l)*den
    return W,den

def parts(n,M,p=(0,)):
    """Unlabelled set partitions, one restricted-growth sequence each."""
    c=max(p)+1
    if len(p)==n:
        if c==M:
            yield p
    elif c+(n-len(p))>=M:
        for a in range(min(c+1,M)):
            yield from parts(n,M,p+(a,))

def payoff(W,n,p):
    M=max(p)+1
    return [[sum(sum(row[x][l] for x,g in enumerate(p) if g==m)*abs(l-r)
            for l in range(n+1)) for m in range(M) for r in range(n+1)] for row in W]

def linear_system(rows,n):
    """Solve a consistent full-column-rank rational system exactly."""
    mat=[list(map(F,row)) for row in rows]
    for j in range(n):
        i=next((i for i in range(j,len(mat)) if mat[i][j]),None)
        if i is None:
            raise ArithmeticError('Deficient proposed active set')
        mat[i],mat[j]=mat[j],mat[i]
        scale=mat[j][j]
        mat[j]=[x/scale for x in mat[j]]
        for i in range(len(mat)):
            if i!=j and mat[i][j]:
                scale=mat[i][j]
                mat[i]=[a-scale*b for a,b in zip(mat[i],mat[j])]
    assert all(not any(row) for row in mat[n:])
    return [r[-1] for r in mat[:n]]

def bound(B,n,M,den,weights):
    # Any non-negative prior yields a rigorous lower bound.
    assert min(weights)>=0 and sum(weights)>0
    nz=[(h,a) for h,a in enumerate(weights) if a]
    s=sum(min(sum(a*B[h][m*(n+1)+r] for h,a in nz)
              for r in range(n+1)) for m in range(M))
    return F(s,den*n*sum(weights))

def exact(B,n,M,den,res):
    # Recover active rows and columns. Numerical cutoffs only select a
    # candidate certificate. Feasibility and equality are checked exactly.
    I=[i for i,v in enumerate(res.x[:-1]) if v>1e-9]
    J=[j for j,v in enumerate(res.ineqlin.marginals) if v< -1e-9]
    H=[j for j,v in enumerate(res.ineqlin.residual) if v<1e-10]
    T=[i for i,v in enumerate(res.lower.marginals[:-1]) if v<1e-10]
    C1=[[int(i//(n+1)==m) for i in I]+[0,1] for m in range(M)]
    C1.extend([[B[h][i] for i in I]+[-1,0] for h in H])
    v=linear_system(C1,len(I)+1)
    probs=v[:-1]
    assert min(probs)>=0
    # Evaluate the deterministic conditional mean, which weakly dominates
    # the random mixture of grid decisions by Jensen's inequality.
    q=[sum(a*(i%(n+1)) for i,a in zip(I,probs) if i//(n+1)==m)/n for m in range(M)]
    assert all(0<=t<=1 for t in q)
    def eval_one(row,m):
        d=q[m]*n
        r=d.numerator//d.denominator
        a=d-r
        start=m*(n+1)
        return (1-a)*row[start+r]+a*row[start+min(r+1,n)]
    risk=max(sum(eval_one(row,m) for m in range(M)) for row in B)/(den*n)
    C2=[[1]*len(J)+[0]*M+[1]]
    C2.extend([[B[h][i] for h in J]+[-int(i//(n+1)==m) for m in range(M)]+[0] for i in T])
    x=linear_system(C2,len(J)+M)
    prior=[F(0)]*len(B)
    for j,val in zip(J,x):
        prior[j]=val
    L=bound(B,n,M,den,prior)
    assert risk==L and risk==v[-1]/(den*n)
    return risk,q,prior

def solve_lp(B,n,M,den):
    A=np.array(B,dtype=float)/(den*n)
    dim=M*(n+1)+1
    C0=np.zeros((M,dim))
    for m in range(M):
        C0[m,m*(n+1):(m+1)*(n+1)]=1.
    res=linprog(np.eye(1,dim,dim-1).ravel(), A_ub=np.column_stack((A,-np.ones(len(A)))),
                b_ub=np.zeros(len(A)),A_eq=C0,b_eq=np.ones(M),method='highs-ds',
                options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    assert res.success,res.message
    return res

def solve(P,k,n,M):
    W,den=law(P,k,n)
    candidates=[]
    threshold=[]
    for p in parts(k+1,M):
        B=payoff(W,n,p)
        res=solve_lp(B,n,M,den)
        # A weak bound can certify easy non-winners, never eliminate an optimum.
        prior=[max(0,round(-v*10**10)) for v in res.ineqlin.marginals]
        lower=bound(B,n,M,den,prior)
        candidates.append((res.fun,p,lower,res))
        if M==2 and list(p)==sorted(p):
            threshold.append(exact(B,n,M,den,res)[0])
    best=F(2)
    tied=[]
    for _,p,lower,res in sorted(candidates):
        if lower>best:
            continue
        B=payoff(W,n,p)
        r,q,prior=exact(B,n,M,den,res)
        if r<best:
            best=r
            tied=[]
        if r==best:
            tied.append((p,q,prior))
    p,q,prior=min(tied)
    return dict(P=P,k=k,n=n,M=M,partitions=len(candidates),optima=len(tied),
                partition=' '.join(map(str,p)),decisions=' '.join(map(str,q)),
                prior=' '.join(f'{h}:{a}' for h,a in enumerate(prior) if a),
                exact_mae=str(best),mae=float(best),
                threshold_mae=str(min(threshold)) if threshold else '',
                threshold_numeric=float(min(threshold)) if threshold else '')

def audit_square():
    checked=0
    for k in range(1,10):
        for n in range(2,15):
            s=(1-1/n)/(1+sqrt(1/k+1/n-1/(k*n)))
            target=(1-s)**2/4
            for P in (k+n,k+n+1,k+n+13):
                W,D=law(P,k,n)
                for R in W:
                    risk=sum(R[x][l]*(.5+s*(x/k-.5)-l/n)**2
                             for x,l in product(range(k+1),range(n+1)))/D
                    assert abs(risk-target)<3e-14
                    checked+=1
    return checked

if __name__=='__main__':
    print('Equalizer risks checked:',audit_square(),flush=True)
    rows=[]
    for P in (18,20,33):
        for M in (1,2,4,7):
            out=solve(P,6,12,M)
            rows.append(out)
            print(P,M,out['partitions'],out['optima'],out['partition'],out['mae'],flush=True)
    with Path('finite_signal.csv').open('w',newline='',encoding='utf8') as f:
        wr=DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        wr.writeheader()
        wr.writerows(rows)
