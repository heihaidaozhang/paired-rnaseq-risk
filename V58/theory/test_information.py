"""Offline tests for Information.tex. No project model imports or network calls."""
from fractions import Fraction as R
from itertools import product
from pathlib import Path
from argparse import ArgumentParser
import json, csv
import numpy as np
from scipy.optimize import linprog

def solve(c,*args,**kwargs):
    fit=linprog(c,*args,method='highs',**kwargs)
    assert fit.success,fit.message
    return fit.fun

def lpcheck(S,k,d,delta):
    """Compare an indistinguishable-mean LP, a decoder LP and the sorted-sum dual."""
    m,n=S.shape
    labels=np.array([v for v in product([0,1],repeat=n) if sum(v)==k])
    signs=np.array(list(product([-1.,1.],repeat=m)))
    diff=np.c_[S,-S]
    direct=-solve(np.r_[-d,d]/n,A_ub=np.vstack([diff,-diff]),b_ub=np.tile(2*delta,2),
                  A_eq=np.kron(np.eye(2),np.ones(n)),b_eq=[k,k],bounds=(0,1))
    # Minimize maximum absolute error of a free affine decoder over all
    # extreme messages per binary outcome. Keep the factor of two explicit.
    W=np.repeat(labels,len(signs),axis=0)
    obs=W@S.T+np.tile(signs*delta,(len(labels),1))
    B=np.c_[obs,np.ones(len(obs))]
    mat=np.c_[np.vstack([B,-B]),-np.ones(2*len(obs))]
    target=2*(W@d)/n
    decoded=solve(np.r_[np.zeros(m+1),1],A_ub=mat,b_ub=np.r_[target,-target],
                  bounds=(None,None))
    # Two individual extrema plus absolute coefficient penalties.
    P=labels@S.T
    D=labels@d
    M=np.zeros((2*len(labels)+2*m,2*m+2))
    M[:len(P),:m]=-P
    M[:len(P),-2]=-1
    M[len(P):2*len(P),:m]=P
    M[len(P):2*len(P),-1]=-1
    M[-2*m:,:m]=np.vstack([np.eye(m),-np.eye(m)])
    M[-2*m:,m:2*m]=-np.tile(np.eye(m),(2,1))
    dual=solve(np.r_[np.zeros(m),2*delta,1,1]/n,A_ub=M,
               b_ub=np.r_[-D,D,np.zeros(2*m)],bounds=(None,None))
    return max(abs(direct-decoded),abs(dual-direct))

def rank(M):
    """Exact Gaussian elimination for small rectangular rational matrices."""
    a=[list(map(R,row)) for row in M]
    lead=0
    for j in range(len(a[0])):
        pivot=next((i for i in range(lead,len(a)) if a[i][j]),None)
        if pivot is None:continue
        a[lead],a[pivot]=a[pivot],a[lead]
        for i in range(lead+1,len(a)):
            w=a[i][j]/a[lead][j]
            a[i]=[v-w*u for v,u in zip(a[i],a[lead])]
        lead+=1
    return lead

def rankcheck(V):
    values=sorted(set(u for row in V for u in row))
    F=[[R(row.count(x),len(row)) for x in values] for row in V]
    def p(row,t):
        return sum(R(t*x,1+t*x) for x in row)/len(row)
    differences=[[p(row,u)-p(row,1) for row in V] for u in range(2,len(values)+2)]
    assert rank(F)==rank(differences)
    assert rank([[w-x[0] for w in x] for x in differences])==rank(F)-1

def synthetic():
    rng=np.random.default_rng(581990)
    errors=[]
    checks=0
    ranks=0
    mixture=0.
    regret=0.
    for n in range(2,9):
        Y=np.array(list(product([0,1],repeat=n)))
        for size in [1,3,14]:
            P=rng.uniform(.01,.99,(6,size,n))
            weights=rng.dirichlet(np.ones(6))
            q=(P*weights[:,None,None]).sum(0)
            D=(P-P[0]).mean(1)
            c=((P**2-P[0]**2).mean((1,2)))
            mu=P.mean(2)
            # Compress to one direction. Test full loss and a mixed action directly.
            H=D-D.mean(1,keepdims=True)
            u,s,v=np.linalg.svd(H,full_matrices=False)
            r=1
            part=(u[:,:r]*s[:r])@v[:r]
            residual=np.sort(H-part,axis=1)
            for y in Y:
                k=y.sum()
                b=((P-y)**2).mean((1,2))
                a=(abs((P-y).mean(2))).mean(1)
                assert np.max(abs((abs(mu-k/n)).mean(1)-a))<2e-14
                assert np.max(abs(b-b[0]-c+2*(D@y)/n))<2e-14
                lo=residual[:,:k].sum(1);hi=residual[:,n-k:].sum(1)
                mid=c-(2*(part@y+D.mean(1)*k)+lo+hi)/n
                radius=(hi-lo)/n
                assert np.max(abs(mid-(b-b[0]))-radius)<2e-14
                est=.7*mid+.3*(a-a[0])
                actual=.7*b+.3*a
                winner=int(np.argmin(est))
                loss=actual[winner]-actual.min()
                regret=max(regret,loss)
                assert loss<=1.4*radius.max()+2e-14
                truth=((q-y)**2).mean()-b[0]
                recovered=(q*q).mean()-(P[0]*P[0]).mean()-2*(weights@(D@y))/n
                mixture=max(mixture,abs(truth-recovered))
                checks+=1
            V=rng.integers(1,n+2,(n,size)).tolist()
            rankcheck(V);ranks+=1
        for V in [[[1]]*n,[[i+1] for i in range(n)],[[1,2],[2,1]]+[[1,1]]*(n-2)]:
            rankcheck(V);ranks+=1
        for k in range(n+1):
            for m in [1,2]:
                S=rng.normal(size=(m,n))
                d=rng.normal(size=n)
                for q in [np.zeros(m),rng.uniform(.001,.2,m)]:
                    errors.append(lpcheck(S,k,d,q))
    assert max(errors)<1e-8 and mixture<1e-12 and regret>0
    return dict(seed=581990,three_way_LP_checks=len(errors),LP_max_error=float(max(errors)),
                rational_rank_checks=ranks,library_tests=checks,mixture_max_error=float(mixture))

def rows(path):
    with path.open(encoding='utf-8',newline='') as f:return list(csv.DictReader(f))

def playback(folder):
    """Replay the eight-sum benchmark using aggregate CSV alone."""
    comparison=rows(folder/'curves.csv')
    nodes=rows(folder/'statistics.csv')
    choices=rows(folder/'choices.csv')
    post=rows(folder/'posthoc.csv')
    assert len(comparison)==12*161 and len(post)==12
    maxerr=0.
    wins=[0,0,0]
    for series in sorted({z['study'] for z in comparison}):
        data=[r for r in comparison if r['study']==series]
        take=[r for r in nodes if r['study']==series and float(r['step'])==.5]
        assert len(take)==8
        n,k=int(take[0]['n']),int(take[0]['k'])
        # Fit local polynomials by solving Vandermonde systems independently.
        z={float(r['shift']):int(r['units'])/1e6 for r in take}
        z[0.]=0.
        x=np.array(sorted(z))
        v=np.array([z[u] for u in x])
        decoded=[]
        for row in data:
            u=float(row['shift'])
            truth=float(row['exact_b'])
            estimate=[]
            for degree in [1,3]:
                left=np.clip(np.searchsorted(x,u)-1-degree//2,0,8-degree)
                I=slice(left,left+degree+1)
                M=np.vander(x[I]-u,N=degree+1,increasing=True)
                value=np.linalg.solve(M,v[I])[0]
                calc=float(row['offset'])+(-2 if 2*k<=n else 2)*value
                pred,rad=('approx_b','bound') if degree==1 else ('cubic_b','cubic_bound')
                maxerr=max(maxerr,abs(float(row[pred])-calc))
                assert abs(calc-truth)<=float(row[rad])+1e-12
                estimate.append(calc)
            assert abs(float(row['approx_a'])-float(row['exact_a']))<1e-12
            decoded.append([u,truth,*estimate,float(row['exact_a'])])
        shifts,real,linear,cubic,rate=np.array(decoded).T
        block=[r for r in choices if r['study']==series and float(r['step'])==.5]
        block.extend(r for r in post if r['study']==series)
        for j,(a,b) in enumerate([(real,linear),(.5*(real+rate),.5*(linear+rate)),(real,cubic)]):
            best=int(np.argmin(a))
            decision=int(np.argmin(b))
            assert abs(float(block[j]['choice'])-shifts[decision])<1e-12
            assert abs(float(block[j]['best'])-shifts[best])<1e-12
            assert abs(float(block[j]['regret'])-(a[decision]-a[best]))<1e-12
            wins[j]+=int(a[decision]-a[best]<=1e-12)
    assert maxerr<1e-12 and wins==[3,12,9]
    return dict(offline_contrasts=2*len(comparison),replay_max_error=float(maxerr),
                linear_B_wins=wins[0],linear_mixed_wins=wins[1],cubic_B_wins=wins[2])

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Keep assertions enabled')
    p=ArgumentParser(description=__doc__)
    p.add_argument('--folder',type=Path,default=Path(__file__).resolve().parent/'benchmark')
    a=p.parse_args()
    print(json.dumps({**synthetic(),**playback(a.folder)},indent=2))
