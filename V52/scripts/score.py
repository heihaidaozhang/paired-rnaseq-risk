"""Locked analysis of fresh held-out V52 archives. Run at project root."""
from pairing import cohorts,targets
from pathlib import Path as P
import numpy as np,pandas as pd,sys
from scipy.special import expit
from scipy.stats import rankdata,binomtest
from itertools import combinations
sys.path.insert(0,str(P('frozen/v51').resolve()))
from analysis50 import scores
import budget51 as budget
TOL=1e-14
results=P('results')
def persist(df,name):
 df.to_csv(results/(name+'.csv'),index=False,lineterminator='\n',float_format='%.17g')
def logistic(z):return expit(-2.9197880475487454+.7340060990725358*z.clip(-12,12))
def fit(e,stage,tag):
 both=stage=='main'
 p=P(f'fit/{stage}{e}_{tag}_'+('both' if both else 'q')+'.bin')
 assert p.with_suffix('.ok').is_file(),p
 f=np.fromfile(p).reshape(6 if both else 3,-1)
 assert np.isfinite(f).all() and f[0].min()>=0 and f[0].max()<=1
 return f
def get_list(e,D,a):
 mask=(D[0]<=a)&(D[1]!=0)
 mask[np.loadtxt(f'exclude{e}.txt',int)-1]=False
 ix=np.flatnonzero(mask)
 return ix,np.sign(D[1,ix])
def reference_loss(p,y):
 res={a['rule']:a['loss'] for a in budget.compare(np.array(p),np.array(y),6)}
 assert len(res)==10
 res.update(delta=res['sign_split']-res['positive'],gainRaw=res['raw']-res['positive'],gainAvg=res['sign_averaged']-res['positive'],allocation=res['sign_split']-res['sign_averaged'],k2gain=scores(np.asarray(p),np.asarray(y))['gain'])
 assert abs(res['delta']-res['gainAvg']-res['allocation'])<1e-12 and res['allocation']>=-1e-12
 return res
def score_predictions(p,y,off,extra=None):
 # p indexes source pilots; y indexes validation blocks.
 assert p.shape[1]==y.shape[1] and p.shape[1]>0
 n=p.shape[1];s=y.sum(axis=1);neg=n-s;m=p.mean(1)
 mat=lambda q:q@y.T
 def keep(x):
    if off:np.fill_diagonal(x,np.nan)
    return x
 brier=keep((np.sum(p*p,axis=1)[:,None]+s[None]-2*mat(p))/n)
 auc=keep(1-(mat(rankdata(p,axis=1))-.5*s*(1+s))/np.maximum(1,s*neg))
 auc[:,s*neg==0]=np.nan
 def ave(x):return float(np.nanmean(x)) if np.isfinite(x).any() else np.nan
 def flat(c):
    c=np.broadcast_to(c,m.shape)[:,None]
    return ave(keep(c*c+(1-2*c)*(s/n)[None,:])),ave(keep(abs(c-(s/n)[None,:])))
 bm,mae=flat(m)
 out=dict(brier=ave(brier),constant=bm,gainBrier=bm-ave(brier),halfBrier=.25,rankLoss=ave(auc),rateMAE=mae,meanP=m.mean(),meanY=s.mean()/n,bias=m.mean()-s.mean()/n,comparisons=np.isfinite(brier).sum(),validRank=np.isfinite(auc).sum())
 if extra is not None:out['historyBrier'],out['historyMAE']=flat(extra)
 return out
def readblocks(e,stage,j):
 return [np.stack([fit(e,stage,f'{j}{tag}{k}') for k in range(8)]) for tag in ['P','Y']]
def eval_block(e,stage,j,D,A,B,a,b,detail=False):
 ix,sg=get_list(e,D,a)
 out=dict(study=e,stage=stage,draw=j+1,alpha=a,beta=b,rows=len(ix))
 pred=[]
 if len(ix)==0:return out,pred
 q=logistic(A[:,2,ix]*sg);y=((B[:,0,ix]<=b)&(B[:,1,ix]*sg>0)).astype(float)
 p0=q.mean(1);y0=y.mean(1)
 out.update(meanP=p0.mean(),meanY=y0.mean(),**{f'{x}{i}':z for x,arr in [('p',p0),('y',y0)] for i,z in enumerate(arr)},**reference_loss(p0,y0))
 if detail:
    for rule,z in [('CalQL',q),('voom',logistic(A[:,5,ix]*sg))]:
        pred.append(dict(study=e,draw=j+1,rows=len(ix),rule=rule,**score_predictions(z,y,True)))
 return out,pred
def compute(e,stage):
 D=fit(e,'main','0D');rows=[];metrics=[]
 if stage=='main':
    for j in range(8):
        A,B=readblocks(e,stage,j)
        for a in (.01,.05,.10):
            for b in (.01,.05,.10):
                x,y=eval_block(e,stage,j,D,A,B,a,b,a==b==.05);rows.append(x);metrics+=y
    persist(pd.DataFrame(metrics,columns=list(metrics[0]) if metrics else ['study','draw','rows','rule','brier','constant','gainBrier','halfBrier','rankLoss','rateMAE','meanP','meanY','bias','comparisons','validRank']),'forecasts'+e)
 elif stage=='redraw':
    for j in range(24):
        d=fit(e,stage,str(j)+'D');A,B=readblocks(e,stage,j)
        rows.append(eval_block(e,stage,j,d,A,B,.05,.05)[0])
 elif stage=='influ':
    A,B=readblocks(e,'main',0)
    for j in range(96):
        a,b=A[:,:3].copy(),B[:,:3].copy()
        k,r=divmod(j,12)
        if r<6:a[k]=fit(e,stage,f'{j}P{k}')
        b[k]=fit(e,stage,f'{j}Y{k}')
        rows.append(eval_block(e,stage,j,D,a,b,.05,.05)[0])
 else:raise ValueError(stage)
 persist(pd.DataFrame(rows),stage+e)
def tables(stage):
 x=pd.concat([pd.read_csv(results/(stage+e+'.csv')) for e in cohorts],ignore_index=True)
 if 'delta' not in x:x['delta']=np.nan
 assert x.shape[0]==len(cohorts)*dict(main=72,influ=96,redraw=24)[stage]
 def summary(a):
    n=len(a);m=sum(a.rows>0);v=a.delta.dropna();w=sum(v>TOL)
    assert m==len(v)
    t=dict(n=n,eligible=m,wins=w,first=a.delta.iloc[0],mean=v.mean(),median=v.median(),minimum=v.min(),maximum=v.max(),q10=v.quantile(.1),q90=v.quantile(.9),negative=sum(v < -TOL),ties=m-w-sum(v < -TOL))
    if stage=='redraw':
        ci=binomtest(w,n).proportion_ci(.95,method='exact')
        t.update(conditionalMC_low=ci.low,conditionalMC_high=ci.high)
    return t
 if stage=='main':
    y=x.query('alpha==0.05 and beta==0.05')
    ss=[]
    methods=['raw','signed','positive','half','zero','pilotVariance','weight_split','weight_averaged','sign_split','sign_averaged','gainRaw','gainAvg','allocation','k2gain']
    for e,a in y.groupby('study',sort=False):
        vs={m:a[m].mean() if m in a else np.nan for m in methods}
        ss.append(dict(study=e,rows=a.rows.iloc[0],**summary(a),**vs))
    r=pd.DataFrame(ss);r['success']=(r.eligible==8)&(r['mean']>TOL)
    persist(r,'primary')
    t=pd.DataFrame([dict(study=e,alpha=u,beta=v,rows=a.rows.iloc[0],**summary(a)) for (e,u,v),a in x.groupby(['study','alpha','beta'],sort=False)])
    persist(t,'thresholds')
    loo=[]
    for e in r.study:
        z=r[r.study!=e]
        loo.append(dict(omitted=e,eligible=sum(z.eligible>0),wins=sum(z.success),average=z['mean'].mean(),median=z['mean'].median(),strict=bool(z.success.all() and len(z)>=3)))
    persist(pd.DataFrame(loo),'leave_one_study')
    m=pd.concat([pd.read_csv(results/('forecasts'+e+'.csv')) for e in cohorts])
    if len(m):
        u=m.drop(columns='draw').groupby(['study','rule'],sort=False).mean(numeric_only=True).reset_index()
        u['validRank']=u.validRank*8;u['comparisons']=u.comparisons*8
        persist(u,'forecast_summary')
    print(r[['study','rows','mean','gainAvg','gainRaw','success']].to_string(index=False))
 else:
    sh=pd.DataFrame([dict(study=e,**summary(a)) for e,a in x.groupby('study',sort=False)])
    if stage=='influ':
        ref=pd.read_csv(results/'primary.csv').set_index('study')['first']
        sh['first_reference']=sh.study.map(ref)
        sh['max_abs_change']=np.maximum(abs(sh.maximum-sh.first_reference),abs(sh.minimum-sh.first_reference))
        sh['sign_reversals']=np.where(sh.first_reference>TOL,sh.negative,np.where(sh.first_reference < -TOL,sh.wins,0))
    persist(sh,stage+'_summary')
    print(sh.to_string(index=False))
if __name__=='__main__':
 for s in sys.argv[1:] or ['main','redraw','influ']:
    for e in cohorts:compute(e,s)
    tables(s)
