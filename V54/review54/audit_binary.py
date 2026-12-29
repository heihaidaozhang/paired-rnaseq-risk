"""Independent numerical witnesses and lower-bound checks for Proposition 2.

Run next to audit_joint.py with Python 3.11, NumPy and SciPy.
"""
from itertools import product
import numpy as np
from audit_joint import check

def main():
    G=4
    y=np.array(list(product([0.,1.],repeat=G)))
    r=y.mean(axis=1)
    rng=np.random.default_rng(5407)
    examples=0
    maxerr=0.
    tests=[]
    for law in ['exchangeable','nonuniform']:
        # e=0 has exactly one event, e=1 exactly three in every panel.
        probs=np.zeros((2,len(y)))
        probs[0,r==.25]=[.25]*4 if law=='exchangeable' else [.1,.3,.4,.2]
        probs[1,r==.75]=[.25]*4 if law=='exchangeable' else [.25,.45,.15,.15]
        u=probs@y
        x=u.mean(axis=1)
        delta=x[1]-x[0]
        c=(u*(1-u)).mean(axis=1)
        for eps in [.05,.17,.31,.49]:
            w=np.array([[1-eps,eps],[eps,1-eps]])
            for t in [0.,.25,.75,1.,1.25]:
                a=eps*delta+t*(1-2*eps)*eps*delta
                gamma=max(0., eps*delta-(a-eps*delta)/(1-2*eps))
                q=w@u + gamma*np.array([[-1.],[1.]])
                if q.min()<0 or q.max()>1:
                    continue
                theory=eps*(1-eps)*np.mean((u[0]-u[1])**2)+gamma**2
                # Evaluate the original losses against the full data law.
                v=((q[:,None,:]-y[None,:,:])**2).mean(2)
                actual=(w*(probs@v.T)).sum(1)-c
                err=abs(actual-theory).max()
                maxerr=max(maxerr,err)
                mae=(w*(probs@abs(q.mean(1)[:,None]-r).T)).sum(1)
                assert err<1e-12 and max(mae-a)<1e-12
                examples+=1
                if t==0:
                    P=np.repeat(probs[:,None,:],2,axis=1)
                    assert check(w,P,c,np.full(2,a-1e-4),examples) is None
    # Randomized binary panel-law stress test, retaining the maximum
    # actual panel error as the permitted budget for each trial.
    for _ in range(1000):
        p=rng.dirichlet(np.full(len(y),.3),size=2)
        u=p@y
        D=abs(u[0].mean()-u[1].mean())
        e=rng.uniform(0,.49)
        w=np.array([[1-e,e],[e,1-e]])
        c=(u*(1-u)).mean(axis=1)
        q=rng.uniform(size=(2,G))
        a=max((w*(p@abs(q.mean(1)[:,None]-r).T)).sum(1))
        g=max(0.,e*D-(a-e*D)/(1-2*e))
        bound=e*(1-e)*np.mean((u[0]-u[1])**2)+g*g
        v=((q[:,None,:]-y[None,:,:])**2).mean(2)
        actual=max((w*(p@v.T)).sum(1)-c)
        assert a>=e*D-1e-13 and actual>=bound-1e-13
        tests.append(actual-bound)
    print('Attainment cases',examples,'max absolute discrepancy',maxerr)
    print('Random lower-bound checks',len(tests),'minimum slack',min(tests))
if __name__=='__main__':
    main()
