"""V53 comparison and finite decisions. Python 3.11. Use run.py from package root."""
from pathlib import Path as P
import numpy as np, pandas as pd, os,hashlib,itertools
from scipy.optimize import minimize
from scipy.special import expit,logit
from scipy.stats import rankdata
R=P('results');R.mkdir(exist_ok=True)
B=P(os.environ.get('V52','base52'))
def save(a,t):
    u=pd.DataFrame(a)
    assert len(u)
    u.to_csv(R/(t+'.csv'),index=False,float_format='%.15g',lineterminator='\n')
def verify():
    for d,fn in [(P('code'),'plan.sha256'),(B,'SHA256SUMS.txt')]:
        for l in (d/fn).read_text().splitlines():
            s,k=l.split('  ',1)
            assert hashlib.sha256((d/k).read_bytes()).hexdigest()==s,k
    assert len((B/'SHA256SUMS.txt').read_text().splitlines())==393
def training():
    raw=np.load(B/'payload/development_scores.npz')
    z=raw['z'];y=raw['y'].astype(float)
    a=pd.read_csv(B/'payload/development_index.csv')
    labs,g=np.unique(a.study,return_inverse=True)
    w=1/(15*np.bincount(g)[g]*a.sampled.values)
    n=a.sampled.values
    g=np.repeat(g,n);w=np.repeat(w,n)
    assert len(y)==550561 and np.allclose(np.bincount(g,w),1/15)
    return z,y,w,g,labs
alpha,beta=-2.9197880475487454,.7340060990725358
def features(z,spline):
    return np.column_stack([np.ones(len(z)),z]+([np.maximum(z-t,0) for t in (-2,0,2,4,6,8)] if spline else []))
def logreg(z,y,w,spline):
    X=features(z,spline)
    def obj(c):
        v=X@c
        return w@(np.logaddexp(v,0)-y*v)+.0005*c[1:]@c[1:], X.T@(w*(expit(v)-y))+.001*np.r_[0,c[1:]]
    # Aggregate exact ties before optimization.
    u,q=np.unique(z,return_inverse=True)
    Q=np.bincount(q,w)
    y=np.bincount(q,w*y)/Q;w=Q;X=features(u,spline)
    res=minimize(obj,np.zeros(X.shape[1]),jac=True,method='BFGS',options={'gtol':1e-9,'maxiter':400})
    assert np.linalg.norm(res.jac)<1.e-7,res
    c=res.x
    return (lambda t:expit(features(t.ravel(),spline)@c).reshape(t.shape)),c,np.linalg.norm(res.jac)
def iso(z,y,w):
    u,g=np.unique(z,return_inverse=True)
    S=np.bincount(g,w*y);W=np.bincount(g,w)
    # Pooled adjacent violators. Predict by linear interpolation between group boundaries.
    k=0;end=np.empty(len(u),int)
    for i in range(len(u)):
        S[k]=S[i];W[k]=W[i];end[k]=i;k+=1
        while k>1 and S[k-1]*W[k-2]<S[k-2]*W[k-1]:
            S[k-2]+=S[k-1];W[k-2]+=W[k-1];end[k-2]=i;k-=1
    cal=np.repeat(S[:k]/W[:k],np.diff(np.r_[-1,end[:k]]))
    assert np.min(np.diff(cal))>=-1.e-12 and abs(w@cal[g]-w@y)<1.e-11
    # KKT prefix residual and orthogonality checks
    residual=np.bincount(g,w*(y-cal[g]))
    assert residual.cumsum().min()>-1e-10 and abs(residual@cal)<1e-10
    return lambda t:np.interp(t,u,cal)
def models(z,y,w):
    w=w/w.sum()
    out={'Intercept':lambda t:np.full(t.shape,w@y)}
    coef=[]
    for name,s in [('Logistic',False),('Spline',True)]:
        out[name],c,n=logreg(z,y,w,s);coef.append([name,n,*c])
    out['Isotonic']=iso(z,y,w)
    return out,coef
def build():
    z,y,w,g,labs=training()
    cv=[];co=[]
    for i,lab in [*enumerate(labs),(-1,'Full')]:
        r=g!=i
        m,c=models(z[r],y[r],w[r])
        for row in c:
            co.append(dict(omitted=lab,method=row[0],norm=row[1],**{'coef'+str(j):x for j,x in enumerate(row[2:])}))
        if i==-1:break
        for name,f in m.items():
            p=f(z[~r]);cv.append(dict(study=lab,method=name,loss=np.average((p-y[~r])**2,weights=w[~r]),rows=len(p)))
        print('held out',lab,flush=True)
    save(cv,'development_cv');save(co,'coefficients')
    return m
def score(p,y):
    # mean over pilots and the disjoint panels in a single assignment
    m=p.mean(1)
    n=p.shape[1]
    assert y.shape[2]==n and np.isfinite(p).all() and (p>=0).all() and (p<=1).all()
    ranks=rankdata(p,axis=1,method='average').mean(0)
    hit=y.sum(2)
    b=((p*p).mean() + y.mean(2) - 2*y@p.mean(0)/n).mean(1)
    a=hit*(n-hit)
    auc=np.divide(y@ranks-hit*(hit+1)/2,a,out=np.full(a.shape,np.nan),where=a>0)
    d=m[None,:,None]-y.mean(2)[:,None,:]
    return dict(brier=b,absError=np.abs(d).mean((1,2)),bias=d.mean((1,2)),observed=y.mean((1,2)),forecast=np.full(len(y),p.mean()),auc=auc.mean(1))
keys=['244679','283313','306437M','306437P','306437A','137430','141571','65832']
def target(e):
    t=pd.read_csv(B/f'replay/target{e}.tsv.gz',sep='\t')
    i=t.row.to_numpy()-1;y=t.iloc[:,1:].to_numpy().T.reshape(24,-1,len(i)).astype(float)
    assert len(set(i))==len(i) and np.isin(y,[0,1]).all()
    return i,y
def extras(m,i):
    a=np.load(B/'payload/frozen_source.npz');p=a['p'][:,i];h=a['y'][:,i].astype(float)
    others=h.sum(0)-h
    z=np.clip((logit(p)-alpha)/beta,-12,12)
    assert np.max(abs(expit(alpha+beta*z)-p))<1e-12
    out={'Frozen':p,**{name:f(z) for name,f in m.items()}}
    out.update(OwnMean=p.mean(1,keepdims=True)+np.zeros_like(p),History=np.broadcast_to(others.mean(1,keepdims=True)/13,p.shape),Frequency=others/13,Jeffreys=(others+.5)/14)
    return out
def evaluate(m):
    tol=1e-7  # Ignore optimizer-scale gaps in descriptive win counts.
    rows=[];sums=[];full=[]
    transfer=pd.read_csv(B/'expected/transfer_summary.csv')
    for e in keys:
        i,y=target(e);pred=extras(m,i)
        base=score(pred['Frozen'],y)
        for name,p in pred.items():
            a=score(p,y)
            d=a['brier']-base['brier'];ma=a['absError']-base['absError']
            info=dict(target=e,method=name,sourceExtra=162 if name in ('Frequency','History','Jeffreys') else 6,mapped=len(i),panels=y.shape[1])
            for j in range(24):
                rows.append(dict(**info,draw=j+1,**{k:v[j] for k,v in a.items()}))
            sums.append(dict(**info,**{k:v[0] for k,v in a.items()},deltaBrier=d[0],deltaMAE=ma[0],drawsBetterBrier=int(sum(d< -tol)),drawsBetterMAE=int(sum(ma< -tol)),drawsBoth=int(sum((ma< -tol)&(d< -tol))),averageBrier=a['brier'].mean(),averageMAE=a['absError'].mean()))
            if e in ['283313','244679']:
                bits=np.load(B/f'replay/pools{e}.npz')['event']
                def gain(prediction):
                    q=pred['Frozen']
                    g=(prediction**2).mean()-(q**2).mean()
                    v=2*(q.mean(0)-prediction.mean(0))/len(i)
                    return np.concatenate([g+np.unpackbits(bits[u:u+256],axis=1,count=len(i))@v for u in range(0,len(bits),256)]).reshape(-1,y.shape[1]).mean(1)
                g=gain(p)
                full.append({**info,'assignments':len(g),'better':int((g< -tol).sum()),'meanDelta':g.mean(),'minDelta':g.min(),'maxDelta':g.max()})
    save(rows,'benchmark_draws');save(sums,'benchmark_first');save(full,'benchmark_pool')
    for t in ['development_cv','benchmark_first']:
        a=pd.read_csv(R/(t+'.csv'))
        print(a.groupby('method').loss.mean() if t=='development_cv' else a.pivot(index='method',columns='target',values='brier').round(5).to_string())
if __name__=='__main__':
    verify();evaluate(build())