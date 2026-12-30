"""Count-conditional decisions for aligned (pilot,gene) probability matrices. No labels."""
import numpy as np
EPS=1.e-10
def probs(p):
    p=np.atleast_2d(np.asarray(p,float))
    if p.ndim!=2 or not p.size or not np.all((0<=p)&(p<=1)): raise ValueError("Invalid probability matrix")
    return p
def envelope(n,center,radius):
    if n<1 or not 0<=center<=1 or not 0<=radius<=1: raise ValueError("Invalid envelope")
    return max(0,int(np.floor(n*(center-radius)))),min(n,int(np.ceil(n*(center+radius))))
def slab(p,lo,hi):
    p=probs(p)
    n=p.shape[-1]
    if not 0<=lo<=hi<=n or lo!=int(lo) or hi!=int(hi): raise ValueError("Invalid count interval")
    q=p.copy()
    m=p.mean(1)
    t=np.clip(m,lo/n,hi/n)
    use=t!=m
    if use.any():
        left=np.full(use.sum(),-1.);right=-left
        for _ in range(49):
            shift=(left+right)/2
            small=np.clip(p[use]+shift[:,None],0,1).mean(1)<t[use]
            left=np.where(small,shift,left);right=np.where(small,right,shift)
        q[use]=np.clip(p[use]+shift[:,None],0,1)
    assert np.max(abs(q.mean(1)-t))<1e-12
    return q
def worst(q,p):
    q,p=probs(q),probs(p)
    if p.shape!=q.shape: raise ValueError("Require aligned matrices")
    n=q.shape[1];k=np.arange(n+1)/n
    b=np.mean(q*q-p*p)-2*np.r_[0.,np.cumsum(np.sort((q-p).mean(0)))]/n
    a=np.mean(abs(q.mean(1)[:,None]-k)-abs(p.mean(1)[:,None]-k),axis=0)
    return b,a
def gate(q,refs,lo,hi):
    q=probs(q)
    if not refs or not 0<=lo<=hi<=q.shape[1]: raise ValueError("Invalid certificate request")
    curves=[worst(q,p) for p in refs]
    b,a=np.max(curves,axis=0)
    safe=(b<-EPS)&(a<-EPS)
    return bool(safe[lo:hi+1].all()),safe,b,a
if __name__=="__main__":
    import argparse
    ap=argparse.ArgumentParser(description='Project a pilots-by-genes CSV (no headers) using integer count limits')
    ap.add_argument('csv');ap.add_argument('lo',type=int);ap.add_argument('hi',type=int);ap.add_argument('output')
    z=ap.parse_args()
    p=np.loadtxt(z.csv,delimiter=',',ndmin=2);q=slab(p,z.lo,z.hi)
    np.savetxt(z.output,q,delimiter=',')
    ok,_,b,a=gate(q,[p],z.lo,z.hi)
    print('Strict dual improvement conditional on count interval:',ok)
    print('Worst changes (Brier, absolute rate):',b[z.lo:z.hi+1].max(),a[z.lo:z.hi+1].max())

