"""Exploratory frozen-study decision experiment. Randomize complete procedures, never gene probabilities.
Primal is specialized to equal weights and small TV radii. Dual handles general radii.
"""
import argparse
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from transport import rules,certificate


def dual(G,p,rho,frontier=None):
    # G: (study, policy, contrast). y[d,s]=lambda[d] q[d,s] with lambda[d]=sum_s y[d,s].
    n,h,m=G.shape
    a=np.zeros((h+2*n*m+m,2*n*m+1))
    a[:h,:n*m]=G.transpose(1,2,0).reshape(h,-1)
    a[:h,-1]=-1
    for d in range(m):
        j=slice(d*n,(d+1)*n)
        k=slice((m+d)*n,(m+d+1)*n)
        a[h+d,j]=-2*rho
        a[h+d,k]=1
        for sign in [1,-1]:
            i=h+m+(d if sign==1 else d+m)*n
            a[i:i+n,j]=sign*(np.eye(n)-p[:,None])
            a[i:i+n,k]=-np.eye(n)
    c=np.zeros(a.shape[1]);c[-1]=1
    b=np.zeros_like(c);b[:m*n]=1
    rhs=np.zeros(len(a))
    if frontier is not None:
        baseline,burden=frontier
        if np.min(burden)!=0 or np.max(burden)<=0:raise ValueError('need free and paid strategies')
        rhs[:h]=baseline
        a[:h,-1]=-np.array(burden)
    ans=linprog(c,A_ub=a,b_ub=rhs,A_eq=b[None,:],b_eq=[1.],
                bounds=[(0,None)]*(len(c)-1)+[(None,None)],method='highs')
    if not ans.success:raise RuntimeError(ans.message)
    return ans.fun


def primal(G,rho):
    n,h,m=G.shape
    if n<2 or not 0<=rho<=1/n:raise ValueError('two or more studies and rho <=1/n required')
    p=np.ones(n)/n
    e=np.eye(n)
    # L1 diameter polytope in the sum-zero hyperplane, wholly feasible at these radii.
    points=np.array([p+rho*(e[i]-e[j]) for i in range(n) for j in range(n) if i!=j])
    gains=np.einsum('ts,shd->tdh',points,G).reshape(-1,h)
    a=np.column_stack([-gains,np.ones(len(gains))])
    ans=linprog(np.r_[np.zeros(h),-1.],A_ub=a,b_ub=np.zeros(len(a)),
                A_eq=[np.r_[np.ones(h),0.]],b_eq=[1.],bounds=[(0,None)]*h+[(None,None)],method='highs')
    if not ans.success:raise RuntimeError(ans.message)
    x=ans.x[:h]
    gap=abs(-ans.fun-dual(G,p,rho))
    if gap>1e-8:raise ArithmeticError('dual mismatch')
    return -ans.fun,x,gap


def report(root,outfile):
    import pandas as pd
    labels,loss=rules(root,'QL')
    studies={'PSORT':(loss[145091]+loss[145092])/2,'ARROW':loss[197056],'ESPRIT':loss[268958]}
    candidates=labels[:4]+['joint6_1','joint12_1']
    a=np.stack(list(studies.values()))[:,[labels.index(j) for j in candidates]]
    count=np.array([0,0,0,0,6,12],dtype=float)
    free=a[:,:4,:]
    results=[]
    for hold in [None,*studies]:
        rows=np.array([hold!=k for k in studies])
        test=np.ones(len(studies),dtype=bool) if hold is None else ~rows
        for rho in [0.,.1,.25]:
            raw=(free[:,None,:,:]-a[:,:,None,:])[rows].reshape(rows.sum(),6,-1)
            baseline=primal(raw[:,:4,:],rho)[0]
            price=dual(raw,np.ones(rows.sum())/rows.sum(),rho,(baseline,count))
            for lam in [0.,.001]:
                for h in [4,6]:
                    g=free[:,None,:,:]-a[:,:h,None,:]-lam*count[None,:h,None,None]
                    m,x,gap=primal(g[rows].reshape(rows.sum(),h,-1),rho)
                    cost=x@count[:h]
                    gtest=np.einsum('sjbl,j->sbl',g[test],x)
                    t=certificate(gtest,rho=rho)
                    if hold is None and abs(t['margin']-m)>1e-8:raise ArithmeticError('replay failed')
                    b,r=np.einsum('sjl,j->sl',a[test,:h],x).mean(0)
                    results.append(dict(held_out=hold or 'none',rho=rho,unit_price=lam,policies=h,
                        train_margin=m,price_threshold=price,extra=cost,brier=b,mae=r,
                        gain_B_main=free[test,0,0].mean()-b,gain_A_main=free[test,0,1].mean()-r,
                        gain_B_voom=free[test,3,0].mean()-b,gain_A_voom=free[test,3,1].mean()-r,
                        eval_margin=t['margin'],**dict(zip(candidates,np.pad(x,(0,6-h))))))
    pd.DataFrame(results).to_csv(outfile,index=False,float_format='%.10g',lineterminator='\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',required=True)
    parser.add_argument('--out',required=True)
    args=parser.parse_args()
    report(args.input,args.out)
