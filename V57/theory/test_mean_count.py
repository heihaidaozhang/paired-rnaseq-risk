"""Compare the count-hull criterion with linear programs on all binary vectors."""
import numpy as np
from itertools import product
from scipy.optimize import linprog

def joint(k,B,A,t):
    # Minimize maximum contrast, one weight per possible allocation.
    c=np.r_[np.zeros(len(k)),1.]
    M=np.vstack([B,A])
    sol=linprog(c,A_ub=np.c_[M,[-1.,-1.]],b_ub=[0.,0.],
                A_eq=np.c_[np.vstack([np.ones_like(k),k]),[0.,0.]],b_eq=[1.,t],
                bounds=[(0.,None)]*len(k)+[(None,None)],method='highs')
    assert sol.success
    return sol.fun

def check():
    rng=np.random.default_rng(570911)
    discrepancies=[]
    for n in range(1,9):
        x=np.array(list(product([0.,1.],repeat=n)))
        k=x.sum(1)
        grid=np.arange(n+1)
        for j in [1,3,14]:
            p,q=rng.random((2,j,n))
            b=(((q-x[:,None,:])**2-(p-x[:,None,:])**2)).mean((1,2))
            a=(abs(q.mean(1)-k[:,None]/n)-abs(p.mean(1)-k[:,None]/n)).mean(1)
            d=np.sort((q-p).mean(0))
            c=(q*q-p*p).mean()
            H,L=[c-2*np.r_[0,np.cumsum(z)]/n for z in (d,d[::-1])]
            G=(abs(q.mean(1)-grid[:,None]/n)-abs(p.mean(1)-grid[:,None]/n)).mean(1)
            for t in [0.,n*1.,rng.uniform(0,n),n*.5]:
                # Chords over all count pairs give the upper concave envelope.
                upper=max(((r-t)*G[l]+(t-l)*G[r])/(r-l) for l in grid for r in grid if r>l and l<=t<=r)
                bmax=np.interp(t,grid,H)
                errs=[]
                for f,target in [(a,upper),(b,bmax)]:
                    sol=linprog(-f,A_eq=np.vstack([k,np.ones_like(k)]),b_eq=[t,1.],method='highs')
                    assert sol.success
                    errs.append(abs(target+sol.fun))
                errs.append(abs(joint(k,b,a,t)-joint(grid,L,G,t)))
                discrepancies.append(max(errs))
    assert max(discrepancies)<1e-9
    print("Mean count tests",len(discrepancies),"maximum discrepancy",max(discrepancies))
if __name__=='__main__':
    if not __debug__:raise RuntimeError("Assertions required")
    check()
