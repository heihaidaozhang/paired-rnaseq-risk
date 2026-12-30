"""Apply prespecified pilot-wise proxies and quantify switches on a common target."""
import numpy as np,pandas as pd
from jobs import save,P
eps=1e-10
def table(n):return pd.read_csv('results/'+n+'.csv')
def summarize():
    c=table('choices');p=table('proxies')
    assert (p.original==p.protocol).all(), 'Do not reuse choices across versions if any proxy decisions differ.'
    save(p.assign(change=p.original!=p.protocol,diff=(p.oldgap-p.gap).abs()).groupby(['loss','rule']).agg(n=('change','size'),changed=('change','sum'),max_delta=('diff','max')).reset_index(),'results/clarification.csv')
    sel=[];gain=[];gates=[]
    for (e,ep,l),u in c.groupby(['study','endpoint','loss']):
        for scope,g in [('first',u[u.assignment==1]),('mean',u[u.assignment<=12]),('block2',u[u.assignment==13])]:
            if g.empty:continue
            info=dict(study=e,endpoint=ep,loss=l,scope=scope)
            w,m,h=[g.pivot(index='assignment',columns='rule',values=key) for key in ['value','main','extra']]
            for r,v in g.groupby('rule'):
                sel.append(dict(**info,rule=r,n=len(v),main=v.main.sum(),loss_mean=v.value.mean(),regret=v.regret.mean(),miss=v.wrong.sum(),extra=v.extra.mean()))
            for base in ['ProxyMedian','Development','LowerRate','aux','ProxyBlindFit','ProxyQL','ProxyQLPlus']:
                for rule in ['guide6','guide12','guide6Raw','guide12Raw','Selective']:
                    d=w[base]-w[rule];b=d.mean();x=h[rule].mean()
                    gain.append(dict(**info,base=base,rule=rule,n=len(w),switches=(m[base]!=m[rule]).sum(),
                        helped=(d>eps).sum(),harmed=(d< -eps).sum(),gross=d.clip(lower=0).mean(),harm=-d.clip(upper=0).mean(),
                        gain=b,extra=x,break_even=b/x if x>0 else None,best_fixed_gain=min(w.AlwaysGene.mean(),w.AlwaysMain.mean())-w[rule].mean()))
            u0=w.ProxyMedian-w.guide6;q=h.Selective/6
            assert (q==((m[['ProxyQL','ProxyQLPlus','ProxyBlindFit']].nunique(axis=1)>1).astype(int))).all()
            assert np.allclose(w.ProxyMedian-w.Selective,u0*q,atol=1e-10,rtol=0)
            cov=(q*u0).mean()-q.mean()*u0.mean()
            gates.append(dict(**info,n=len(w),p=q.mean(),gain_never=(q*u0).mean(),gain_always=u0.mean(),equal_cost_gain=cov,
                gain_decline=u0[q==0].mean(),gain_buy=u0[q==1].mean(),uniform_random=q.mean()*u0.mean()))
    for k,v in [('policies',sel),('gain',gain),('gate',gates)]:save(v,'results/'+k+'.csv')
    s=table('scores')
    v=s.query('assignment<=12 and role=="full"')
    save(v.groupby(['study','endpoint','model'])[['observed','forecast','brier','mae']].mean().reset_index(),'results/target.csv')
    t=table('stability').query('assignment<=12')
    save(t.groupby(['study','endpoint','model']).agg({'db6':'mean','da6':'mean','db12':'mean','da12':'mean','B':'sum','A':'sum','either':'sum','both':'sum','forward':'sum','reverse':'sum'}).reset_index(),'results/switches.csv')
    x=table('residual_scores');z=table('residual_choices')
    save(z.groupby(['source','endpoint','loss','rule']).agg(main=('main','sum'),loss_mean=('value','mean'),regret=('regret','mean')).reset_index(),'results/residual_policies.csv')
    out=[]
    for (a,ep),q in x.groupby(['source','endpoint']):
        for model,ref in [('Main','Gene'),('MainCal','GeneCal')]:
            for scope,w in [('first',q[q.assignment==1]),('mean',q)]:
                pivot=w.groupby(['model','role'])[['brier','mae']].mean()
                r=pivot.loc[model]-pivot.loc[ref];d=r.loc[['A','B']].mean()
                out.append(dict(source=a,endpoint=ep,scope=scope,model=model,db6=d.brier,da6=d.mae,db12=r.loc['full','brier'],da12=r.loc['full','mae']))
    save(out,'results/residual_contrasts.csv')
if __name__=='__main__':summarize()
