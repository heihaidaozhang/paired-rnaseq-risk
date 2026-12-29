"""Additional retrospective experiment, conditional on a known archive total."""
from pathlib import Path
from math import comb
import pandas as pd,numpy as np
from scipy.optimize import linprog
from scipy.special import xlogy
from scipy.stats import hypergeom
a=np.load('base52/replay/casemix.npz')
z=pd.read_csv('base52/expected/mix_layout.csv')
y=np.array([[a['y'+str(r)] for r in z[z.psoriasis==k].sort_values('draw').code] for k in range(13)],dtype=float)
u=y.mean(1);r=y.mean(2)
N,D=r.shape
def run(s):
    k,m=np.ogrid[0:N,0:s+1]
    w=hypergeom.pmf(m,21,20-k,s)
    assert np.allclose(w.sum(1),1)
    exact=np.array([[comb(20-i,j)*comb(1+i,s-j)/comb(21,s) for j in range(s+1)] for i in range(N)])
    assert np.allclose(w,exact,atol=1e-14)
    w=w[:,w.sum(0)>0]
    q=w.T@u/w.sum(0)[:,None]
    loss=((u[:,None]-q[None])**2).mean(2)
    ma=abs(r[:,None,:]-q.mean(1)[None,:,None]).mean(2)
    values=(ma*w).sum(1)
    h=w.shape[1]
    # variables h rates, N*h expected absolute residuals, and an upper bound
    S=np.arange(D+1);slopes=(2*S-D)/D
    C=np.c_[np.zeros(N),np.sort(r).cumsum(1)]
    intercept=(C[:,[-1]]-2*C)/D
    from scipy.sparse import lil_matrix
    A=lil_matrix((N*h*(D+1)+N,h+N*h+1))
    b=np.zeros(A.shape[0])
    for i in range(N):
        for j in range(h):
            t=i*h+j;l=slice(t*(D+1),(t+1)*(D+1))
            A[l,j]=slopes.reshape(-1,1);A[l,h+t]=-1;b[l]=-intercept[i]
            A[-1-i,h+t]=w[i,j]
        A[-1-i,-1]=-1
    opt=linprog(np.r_[np.zeros(h+N*h),1],A.tocsr(),b,bounds=(0,1),method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    assert opt.success
    measured=(w*abs(r[:,None,:]-opt.x[None,:h,None]).mean(2)).sum(1).max()
    assert abs(measured-opt.fun)<1e-7
    return dict(pairs=s,messages=h,bits=int(np.ceil(np.log2(h))),mutual_bits=xlogy(w,w/w.mean(0)).sum()/N/np.log(2),
       excess=(loss*w).sum()/N,brier=((u*(1-u)).mean()+(loss*w).sum()/N),worst_at_brier=values.max(),mean_at_brier=values.mean(),minimax_mae=measured)
out=pd.DataFrame([run(i) for i in range(22)])
assert all((out[c].diff().dropna()<=1e-7).all() for c in ['minimax_mae','excess'])
assert np.allclose(out.iloc[[0,-1]].minimax_mae,[.21601632,.06657046])
print(out.iloc[[0,1,6,12,18,21]].round(6).to_string(index=False))
out.to_csv('results/cost.csv',index=False,lineterminator='\n',float_format='%.12g')
