"""No fitting access needed. The first four blocks in each allocation train the secondary methods."""
from pathlib import Path
import numpy as np,pandas as pd
from itertools import combinations,product
from functools import lru_cache
from scipy.special import expit
out=Path('results');out.mkdir(exist_ok=True)
cache=Path('cache')
def save(name,rows):
    pd.DataFrame(rows).to_csv(out/(name+'.csv'),index=False)
def clipnum(t,w):
    return float(np.clip(t/w,0,1)) if w>0 else 0.
@lru_cache(None)
def indices(n,k):
    return np.array(list(combinations(range(n),k)))
def edges(p,y):
    i,j=indices(len(p),2).T
    b=((p[i]-y[j])**2+(p[j]-y[i])**2)/2
    u=.5*(p[i]-p[j])**2+(p[i]-y[i])*(p[j]-y[j])
    d=.5*(y[i]-y[j])**2
    np.testing.assert_allclose(b-d,u,atol=2e-15)
    return b,d,u,.5*(p[i]-p[j])**2
@lru_cache(None)
def overlap(n):
    i=indices(n,2)
    b=(1<<i).sum(axis=1)
    disjoint=(b[:,None]&b)==0
    shared=~disjoint&~np.eye(len(i),dtype=bool)
    return disjoint,shared
def terms(p,y):
    n=len(p);b,d,u,_=edges(p,y)
    disjoint,shared=overlap(n)
    diff=np.outer(b,b)-np.outer(u,u)
    a2=np.diag(diff).mean();a1=diff[shared].mean();a0=diff[disjoint].mean()
    v2=np.outer(d,d)[disjoint].mean()
    L=4*(a1-a0);C=2*(a2-a0)-L
    v=np.var(y,ddof=1);cov=np.cov(p,y)[0,1]
    return dict(v=v,c=cov,v2=v2,L=L,C=C,cRatio=cov/v if v>0 else np.nan)
def theory(t,k):
    return t['v2']+t['L']/k+t['C']/(k*(k-1))
def train(p,y):
    assert len(p)==4
    b,d,u,f=edges(p,y)
    h=u[::-1]
    l=clipnum(np.mean((b-h)*d),np.mean(d*d))
    gamma=clipnum(np.mean(h*u),np.mean(u*u))
    grid=np.arange(5)*.25
    options=[(np.mean((g*np.maximum(0,b-w*d)-h)**2),w,g) for w,g in product(grid,grid)]
    _,w,g=min(options)
    return l,gamma,w,g
def scores(p,y,fit=None):
    b,d,u,f=edges(p,y)
    h=(overlap(len(p))[0]*u).sum(axis=1)/overlap(len(p))[0].sum(axis=1)
    methods=dict(raw=b,signed=u,positive=np.maximum(0,u),half=b-d/2,zero=0*b,pilotVariance=f)
    if fit is not None:
        l,gamma,w,g=fit
        methods.update(partial=b-l*d,normalMoment=gamma*np.maximum(0,u),grid=g*np.maximum(0,b-w*d))
    loss={m:np.mean((t-h)**2) for m,t in methods.items()}
    res=dict(loss,gain=loss['raw']-loss['signed'],meanP=p.mean(),meanY=y.mean(),risk=u.mean(),neg=(u<0).mean())
    if fit is not None:
        # This bound uses the test reference itself, and must never be used for selection.
        res['hindsight']=min(np.mean((z*np.maximum(0,b-r*d)-h)**2) for r,z in product(np.arange(5)*.25,repeat=2))
    return res
def estimate(p,y):
    n=p.shape[1]
    b=(p*p+y*y).mean(axis=1)-2*(p.sum(1)*y.sum(1)-(p*y).sum(1))/(n*(n-1))
    return b,b-y.var(axis=1,ddof=1)
@lru_cache(None)
def partitions(n,k):
    a=indices(n,k)
    return a,np.array([sorted(set(range(n))-set(i)) for i in a])
def direct(p,y,k):
    i,j=partitions(len(p),k)
    b,u=estimate(p[i],y[i])
    h=estimate(p[j],y[j])[1]
    return np.mean((b-h)**2-(u-h)**2)
def compare(rec,p,y,losses,curves,trained,moments):
    t=terms(p,y)
    s=scores(p,y)
    assert abs(s['gain']-theory(t,2))<1.e-12
    moments.append(dict(rec,**t))
    sa=scores(p[:4],y[:4]);sb=scores(p[4:8],y[4:8])
    losses.append(dict(rec,**s,first4=sa['gain'],next4=sb['gain'],Yfirst=p[:4].mean()*0+y[:4].mean(),Ynext=y[4:8].mean()))
    tr=terms(p[:4],y[:4])
    pars=train(p[:4],y[:4])
    check=scores(p[4:],y[4:],pars)
    learned=theory(tr,2)
    selected='signed' if learned>0 else 'raw'
    cast=dict(rec,**check,learnedLambda=pars[0],momentGamma=pars[1],gridLambda=pars[2],gridGamma=pars[3],prediction=learned,signRule=check[selected])
    trained.append(cast)
    for k in range(2,len(p)-5):
        observed=direct(p[4:],y[4:],k)
        predicted=theory(tr,k)
        if k==2:assert abs(observed-check['gain'])<1.e-12
        curves.append(dict(rec,k=k,predicted=predicted,observed=observed,predSign=np.sign(predicted),testSign=np.sign(observed),match=int(np.sign(predicted)==np.sign(observed)),error=abs(predicted-observed),baselineError=abs(observed)))
def run():
    data=pd.read_csv(cache/'blocks.csv',dtype={'study':str})
    losses=[];curves=[];trained=[];moments=[]
    for _,r in data.iterrows():
        if r.rows==0:continue
        info=r[['study','role','draw','alpha','endpoint','rows']].to_dict()
        n=int(r.m)
        p=r[[f'p{i}' for i in range(n)]].to_numpy(float)
        y=r[[f'y{i}' for i in range(n)]].to_numpy(float)
        assert len(p)>=8 and np.isfinite(p+y).all()
        compare(info,p,y,losses,curves,trained,moments)
    for name,rows in [('loss',losses),('budget',curves),('trained',trained),('moment',moments)]:save(name,rows)
    frame=pd.DataFrame(losses)
    roll=[]
    for keys,rs in data.groupby(['role','study','alpha','endpoint']):
        role,e,a,ep=keys
        f=frame[(frame.study==e)&(frame.role==role)&(frame.alpha==a)&(frame.endpoint==ep)]
        info=dict(study=e,role=role,alpha=a,endpoint=ep,draws=len(rs),empty=int(sum(rs.rows==0)),eligible=len(f),medianRows=rs.rows.median())
        if len(f):
            info.update(wins=sum(f.gain>1e-14),ties=sum(f.gain.abs()<=1e-14),losses=sum(f.gain< -1e-14),meanGain=f.gain.mean(),medianGain=f.gain.median(),q10=f.gain.quantile(.1),q90=f.gain.quantile(.9),zeroBetter=sum(f.zero<f.signed))
            if role=='redraw' and len(f)>1:
                for key,u,v in [('gain',f.first4,f.next4),('rate',f.Yfirst,f.Ynext)]:
                    within=np.mean((u-v)**2)/2
                    info[key+'Within']=within
                    info[key+'Between']=np.var((u+v)/2,ddof=1)-within/2
        roll.append(info)
    save('summary',roll)
    train_df=pd.DataFrame(trained)
    sub=train_df[(train_df.alpha==.05)&(train_df.endpoint=='edgeR')]
    methods='raw signed positive half zero pilotVariance partial normalMoment grid signRule hindsight'.split()
    sub.groupby(['role','study'])[methods].mean().to_csv(out/'controls.csv')
    curve=pd.DataFrame(curves)
    b=curve[(curve.alpha==.05)&(curve.endpoint=='edgeR')&(curve.k==2)]
    b.groupby(['role','study']).agg(draws=('draw','size'),predicted=('predicted','mean'),observed=('observed','mean'),hits=('match','sum'),mae=('error','mean'),zeroMAE=('baselineError','mean')).to_csv(out/'direction.csv')
    print('Scored',len(frame),'nonempty assignments and',len(curve),'held-out budgets')
if __name__=='__main__':run()

