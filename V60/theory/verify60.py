"""Separate LP checks of transport, inverse transport, mixed policies and marginal value."""
import numpy as np
from scipy.optimize import linprog
from transport import _move,certificate
from portfolio import primal,dual


def separate(d,p,rho,first=False):
    n=len(d)
    # u_s >= |q_s-p_s|. Minimize either the payoff under a TV budget or
    # TV under the requirement of nonpositive payoff.
    I=np.eye(n)
    D=np.r_[d,np.zeros(n)]
    T=np.r_[np.zeros(n),np.full(n,0.5)]
    opt=linprog(T if first else D,A_ub=np.vstack([np.c_[I,-I],np.c_[-I,-I],D if first else T]),
                b_ub=np.r_[p,-p,0. if first else rho],A_eq=[np.r_[np.ones(n),np.zeros(n)]],b_eq=[1],method='highs')
    if first and opt.status==2:return np.inf
    assert opt.success,opt
    return opt.fun


def check(seed=600012):
    rng=np.random.default_rng(seed)
    maxerr=gap=endpoint=priceerr=0.
    count=0
    for i in range(600):
        n=int(rng.integers(1,10))
        d=rng.integers(-10,11,n)/10
        if i%5==0:d=abs(d)
        if i%7==0:d[0]=0.
        p=rng.integers(0,10,n)
        if p.sum()==0:p[0]=1
        p=p/p.sum()
        rho=(rng.random() if i%3 else i%2)
        v,r,q=_move(d,p,rho)
        assert q.min()>-1e-12 and abs(q.sum()-1)<1e-12 and abs(q-p).sum()/2<=rho+1e-12
        err=abs(v-separate(d,p,rho))
        alt=separate(d,p,rho,True)
        if np.isfinite(r) or np.isfinite(alt):
            err=max(err,abs(r-alt))
            assert _move(d,p,r)[0]<1e-10
        maxerr=max(maxerr,err)
    for i in range(200):
        n=int(rng.integers(2,7));h=int(rng.integers(4,8));m=int(rng.integers(2,8))
        p=np.ones(n)/n
        rho=(i%5)/(4*n)
        # Random artificial games. Include ties and duplicate or inferior paid rules.
        a=rng.random((n,h,2))
        c=rng.random((n,m,2))
        raw=(c[:,None,:,:]-a[:,:,None,:]).reshape(n,h,-1)
        if i%10==0:raw[:,-2:]=raw[:,:2]
        if i%10==1:raw[:,-2:]=raw[:,:2]-.1
        prices=np.r_[np.zeros(h-2),6.,12.]
        b,x,e=primal(raw[:,:-2],rho)
        t=dual(raw,p,rho,(b,prices))
        for eps in [-1e-5,0.,1e-5]:
            G=raw-(t+eps)*prices[None,:,None]
            v,x,e1=primal(G,rho)
            gap=max(gap,e,e1)
            z=(G*x[None,:,None]).sum(1)
            w=min(_move(u,p,rho)[0] for u in z.T)
            endpoint=max(endpoint,abs(w-v))
            if eps>=0:
                priceerr=max(priceerr,abs(v-b))
            else:
                assert v>b+1e-10,(i,b,t,v)
                count+=1
    assert max(maxerr,gap,endpoint,priceerr)<1e-8,(maxerr,gap,endpoint,priceerr)
    print('600 direct and inverse transport checks, 200 synthetic games,',count,'strict improvements below threshold')
    print('Max discrepancies (transport, duality, mixed-rule replay, price boundary)',maxerr,gap,endpoint,priceerr)


if __name__=='__main__':check()
