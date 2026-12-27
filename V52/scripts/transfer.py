"""Evaluate archived directions and probabilities without target-trained predictors."""
from score import *
def old_allocations(p,y):
 ix=budget.sets(len(p),6);n=len(p)
 full=(1<<n)-1
 rest=np.nonzero((budget.masks(ix)[:,None]&(1<<np.arange(n)))==0)[1].reshape(len(ix),n-6)
 B,D,_=budget.subset(p,y,ix)
 rem,vr,_=budget.subset(p,y,rest)
 train=(1<<ix[:,budget.sets(6,4)].astype('int32')).sum(2)
 el=budget.masks(ix)[:,None]^train
 values=np.zeros((2,1<<n));values[:,budget.masks(budget.sets(n,2))]=budget.subset(p,y,budget.sets(n,2))[:2]
 w=budget.fit_parameters(p,y,4,2)[1,train]
 split=values[0,el]-w*values[1,el]
 return dict(positive=np.maximum(B-D,0),split=split,hold=rest,H0=rem-vr,raw=B)
def cross_risk(a,p,y):
 assert len(y)==2
 pred=p[a['hold']]
 ht=((pred-y[0])*(pred-y[1])).mean(1)
 local=a['H0']
 out=dict(mean_external_reference=ht.mean(),mean_internal_reference=local.mean(),allocations=len(ht))
 for key,h in [('external',ht),('internal',local)]:
    M=(a['positive']-h)**2;Q=((a['split']-h[:,None])**2).mean(1)
    av=(a['split'].mean(1)-h)**2
    assert np.max(abs(Q-av-a['split'].var(1)))<2e-14
    out.update({key+'_positive':M.mean(),key+'_sign_split':Q.mean(),key+'_sign_averaged':av.mean(),key+'_raw':np.mean((a['raw']-h)**2),key+'_delta':np.mean(Q-M)})
 shift=2*((a['positive']-a['split'].mean(1))*(ht-local)).mean()
 assert abs(out['external_delta']-out['internal_delta']-shift)<2e-13
 return dict(out,shift=shift)
def bridge():
 f=np.load('source/frozen_predictions.npz')
 primary=[];panels=[];risk=[]
 for e in targets:
    M=np.load(f'work/map{e}.npz');si,ti=M['si'],M['ti'];sign=f['sg'][si]
    assert all(f['symbol'][si]==np.load(f'work/symbol{e}.npy')[ti])
    x=f['p'][:,si];sy=f['y'][:,si];m=sy.mean(1);past=(m.sum()-m)/(len(m)-1)
    n=len(si);N=len(f['symbol']);r=n/N
    cov=dict(mapped=n,total=N,coverage=r)
    q=x.mean(1);ab=old_allocations(q,m)
    target_blocks=np.load(f'work/design{e}.npz')['A']
    full=f['p'][:,~np.isin(np.arange(N),si)]
    # For an unmeasured gene the binary event is common to all source forecasts.
    lo=(full**2).mean(0);hi=((1-full)**2).mean(0)
    for j,blocks in enumerate(target_blocks):
        rows=[]
        for k,b in enumerate(blocks):
            t=fit(e,'bridge',f'{j}Y{k}')
            assert len(t[0])==len(np.load(f'work/symbol{e}.npy'))
            rows.append((t[0,ti]<=.05)&(t[1,ti]*sign>0))
        y=np.asarray(rows,float)
        def tab(a):
            v=score_predictions(x,a,False,past)
            return dict(study=e,draw=j+1,**cov,**v,fullBest=r*v['brier']+np.minimum(lo,hi).sum()/N,fullWorst=r*v['brier']+np.maximum(lo,hi).sum()/N)
        for k,b in enumerate(y):panels.append(dict(panel=k+1,**tab(b[None,:])))
        primary.append(tab(y))
        if len(y)==2:risk.append(dict(study=e,draw=j+1,**cross_risk(ab,q,y.mean(1))))
    original=list(budget.compare(q,m,6))
    ref={a['rule']:a['loss'] for a in original}
    if len(blocks)==2:
        assert abs(risk[-1]['internal_delta']-(ref['sign_split']-ref['positive']))<1e-13
 z=pd.DataFrame(primary)
 persist(z,'transport_draws');persist(pd.DataFrame(panels),'transport_panels');persist(pd.DataFrame(risk),'transport_risk')
 first=z.query('draw==1').copy()
 first['success']=(first.coverage>=.50)&(first.gainBrier>TOL)
 persist(first,'transport_primary')
 u=z.groupby('study',sort=False).agg(n=('draw','size'),gainMean=('gainBrier','mean'),gainMin=('gainBrier','min'),gainMax=('gainBrier','max'),wins=('gainBrier',lambda x:(x>TOL).sum()),averageRateMAE=('rateMAE','mean'),averageRank=('rankLoss','mean')).reset_index()
 persist(u,'transport_sensitivity')
 print(first[['study','mapped','gainBrier','brier','rankLoss','rateMAE','bias','success']].to_string(index=False));print(risk[0])
if __name__=='__main__':bridge()
