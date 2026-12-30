"""Independent synthetic checks of the guide-value statements. No study files or network."""
from itertools import product
from pathlib import Path
import argparse, json
import numpy as np
from scipy.optimize import linprog


def compare(x,y,tol=1e-10):
    err=float(np.max(np.abs(np.asarray(x)-np.asarray(y))))
    assert err<=tol,(x,y,err)
    return err


def exhaustive_intervals():
    # Dollar-free gain units of one quarter. Every choice of intervals on the
    # specified grid for three guide groups and their total. The feasible witness
    # built by moving integer contributions greedily is also on this grid.
    entries=(-4,-2,0,2,4)
    intervals=[(x,y) for x in entries for y in entries if x<=y]
    W=np.array(list(product(range(-4,5),repeat=3)))
    W=W[np.abs(W).sum(1)<=4]
    group_actions=np.array(list(product([0,1],repeat=3)))
    mix=np.array(list(product([0,1,2],repeat=3)))
    scores=W@group_actions.T
    randomized=W@mix.T
    tops=scores.max(1)
    totals=W.sum(1)
    tried=ok=pooled=0
    for bounds in product(intervals,repeat=3):
        lo,hi=np.array(bounds).T
        base=np.all((lo<=W)&(W<=hi),axis=1)
        p=lo[lo>0].sum()
        n=hi[hi<0].sum()
        for lower,upper in intervals:
            tried+=1
            ix=base & (totals>=lower) & (totals<=upper)
            if not ix.any():continue
            claimed=max(p,lower-n)
            # Direct comparison with every subset and every half-randomized rule.
            assert scores[ix].min(0).max()==claimed
            assert randomized[ix].min(0).max()==2*claimed
            assert tops[ix].min()==claimed
            choose=(lo>0) if p>=lower-n else (hi>=0)
            assert (W[ix]@choose).min()==claimed
            ok+=1
            pooled+=int(lower-n>p)
    return dict(interval_boxes=tried,feasible_boxes=ok,aggregate_strictly_better=pooled)


def continuous_intervals(rng):
    # Compute the lower game value as a maximin over all randomized actions
    # by LP duality and separately the upper game value as a min over w.
    worst=0.
    checks=0
    for j in range(1,8):
        I=np.eye(j)
        A=np.vstack([I,-I,np.ones(j),-np.ones(j),np.array(list(product([-1.,1.],repeat=j)))])
        B=np.array(list(product([0.,1.],repeat=j)))
        for _ in range(20):
            w=rng.normal(size=j)
            w=w*rng.uniform(.1,.99)/sum(abs(w))
            lo=w-rng.uniform(0,.35,size=j)
            hi=w+rng.uniform(0,.35,size=j)
            a=w.sum()-rng.uniform(0,.4)
            b=w.sum()+rng.uniform(0,.4)
            rhs=np.r_[hi,-lo,b,-a,np.ones(2**j)]
            # min_w max_action action.w
            upper=linprog(np.r_[np.zeros(j),1.],
                        A_ub=np.vstack([np.c_[A,np.zeros(len(A))],np.c_[B,-np.ones(len(B))]]),
                        b_ub=np.r_[rhs,np.zeros(len(B))],bounds=(None,None),method='highs')
            # max_{0<=q<=1} min_{Aw<=rhs} q.w
            # = -min_{lambda>=0, -1<=A.T lambda<=0} rhs.lambda
            lower=linprog(rhs,A_ub=np.vstack([A.T,-A.T]),b_ub=np.r_[np.zeros(j),np.ones(j)],method='highs')
            assert upper.success and lower.success
            claimed=max(np.maximum(lo,0.).sum(),a-np.minimum(hi,0.).sum())
            chosen=np.where(np.maximum(lo,0.).sum()>=a-np.minimum(hi,0.).sum(),lo>0,hi>=0)
            direct=linprog(chosen.astype(float),A_ub=A,b_ub=rhs,bounds=(None,None),method='highs')
            assert direct.success
            worst=max(worst,compare([upper.fun,-lower.fun,direct.fun],claimed,1e-8))
            checks+=1
    return dict(continuous_games=checks,max_LP_error=worst)


def guide_decisions():
    # Six equiprobable worlds in three equal guide groups. Each contrast D has
    # units of one half. Enumerate every support and every action before guiding.
    labels=np.array(list(product(range(-2,3),repeat=6)),dtype=int)
    sums=labels.reshape(-1,3,2).sum(2)
    total=labels.sum(1)
    sub=np.array(list(product([0,1],repeat=3)))
    pay=(sums@sub.T)
    no_guide=np.minimum(0,total)
    informed=pay.min(1)
    oracle=np.minimum(labels,0).sum(1)
    assert np.array_equal(2*(no_guide-oracle),abs(labels).sum(1)-abs(total))
    assert np.array_equal(2*(informed-oracle),abs(labels).sum(1)-abs(sums).sum(1))
    V=no_guide-informed
    assert np.array_equal(2*V,abs(sums).sum(1)-abs(total))
    assert np.array_equal(V>0,(sums.min(1)<0)&(sums.max(1)>0))
    # Conditional variance of posterior means times 12 squared
    var=3*(sums**2).sum(1)-total**2
    assert np.all(var>=4*V*(V+abs(total)))
    left=3*sums.min(1); right=3*sums.max(1)
    ix=(left<0)&(right>0)
    assert np.all(((right-left)*V)[ix]<=np.minimum(right*(total-left),-left*(right-total))[ix])
    # A two-valued posterior must attain the support chord when it crosses zero.
    two=ix & np.all((3*sums==left[:,None])|(3*sums==right[:,None]),axis=1)
    assert two.any() and np.all(((right-left)*V)[two]==np.minimum(right*(total-left),-left*(right-total))[two])
    for incumbent in [0,1]:
        H=(2*incumbent-1)*sums
        for actions in sub:
            switched=np.abs(incumbent-actions)
            g=H@switched;h=H.sum(1)-g
            used=sums@actions
            assert np.array_equal(incumbent*total-used,g)
            assert np.array_equal(no_guide-used,np.minimum(g,-h))
            # Optimal policy on the two groups formed by the recommendation.
            can_use=np.minimum.reduce([used,total-used,total,np.zeros_like(total)])
            info=np.maximum(g,0)+np.maximum(h,0)-np.maximum(g+h,0)
            assert np.array_equal(no_guide-can_use,info)
            assert np.all((0<=info)&(info<=V))
            regret=(abs(sums)*(actions!=(sums<0))).sum(1)
            assert np.array_equal(used-informed,regret)
    return dict(guide_laws=len(labels),sign_rules_checked=len(labels)*16,
                chord_equalities=int(two.sum()),moment_equalities=int((var==4*V*(V+abs(total))).sum()))


def gate():
    # Five allocations, 0/1 gate, {-1,0,1} guide advantage relative to default.
    U=np.array(list(product([-1,0,1],repeat=5)))
    checks=0
    for q in product([0,1],repeat=5):
        q=np.array(q,dtype=bool)
        count=q.sum()
        gain=U@q
        total=U.sum(1)
        scaled=5*gain-count*total
        direct=(U@(5*q.astype(int)-count))
        assert np.array_equal(direct,scaled)
        if count in (0,5):
            assert np.all(scaled==0)
        else:
            other=total-gain
            assert np.array_equal(gain*(5-count)-other*count,scaled)
            # Charge c in quarters, compare total profit among three strategies.
            for c in range(6):
                net=4*gain-c*count
                always=4*total-5*c
                assert np.array_equal(net>np.maximum(always,0),
                                      (4*other<c*(5-count)) & (c*count<4*gain))
        checks+=len(U)
    return dict(selection_gate_checks=checks)


def calibration(rng):
    nchecks=0
    for n in (2,4,6):
        y=np.array(list(product([0.,1.],repeat=n)))
        for _ in range(40):
            p=rng.uniform(.01,.99,size=(2,3,n))
            adjustment=rng.uniform(-.2,.2,size=(2,1,1))
            q=p*np.exp(adjustment)/(1-p+p*np.exp(adjustment))
            rho=np.abs(q-p).mean((1,2)).sum()
            w=rng.dirichlet(np.ones(len(y)))
            signal=rng.integers(0,4,size=len(y))
            bins=np.unique(signal)
            S=np.array([w*(signal==j) for j in bins])
            P=S.sum(1)
            def direct(f):
                resid=f[None,:,:,:]-y[:,None,None,:]
                B=np.square(resid).mean((2,3))
                A=np.abs(resid.mean(3)).mean(2)
                return [B[:,1]-B[:,0],A[:,1]-A[:,0]]
            for D,E,b in zip(direct(p),direct(q),[2*rho,rho]):
                def game(d):
                    M=(S@d)/P
                    m=w@d
                    return M,m,min(m,0.)-P@np.minimum(0.,M)
                M,m,v=game(D)
                Q,t,z=game(E)
                assert np.max(abs(D-E))<=b+1e-12 and abs(z-v)<=b+1e-12
                assert abs(m)<=b or np.sign(m)==np.sign(t)
                assert np.all((abs(M)<=b)|(np.sign(M)==np.sign(Q)))
                W=M+rng.uniform(-.15,.15,len(P))
                err=P@((W<0)*M-np.minimum(M,0))
                assert err<=P@abs(W-M)+1e-12
                assert err<=.15*P[abs(M)<=.15].sum()+1e-12
                nchecks+=1
    return dict(calibration_and_margin_checks=nchecks)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    opt=argparse.ArgumentParser()
    opt.add_argument('--out',type=Path)
    args=opt.parse_args()
    rng=np.random.default_rng(590127)
    details=dict(seed=590127,**guide_decisions(),**gate(),**exhaustive_intervals(),
                 **continuous_intervals(rng),**calibration(rng))
    text=json.dumps(details,indent=2)
    print(text)
    if args.out:args.out.write_text(text+'\n',encoding='utf8')
