from pathlib import Path as P
import os,sys,hashlib
import numpy as np,pandas as pd
from scipy.stats import rankdata
from decision import gate,slab,envelope,EPS
V=P(os.getenv('V55','../Panel冻结验证V55')).resolve()
D=P('results');D.mkdir(exist_ok=True)
hist=['330551','193309','151243','155176','311770']
baselines='Source Coherence Gene Main Stack Ensemble Projected'.split()
def radius(omit=''):
    s=pd.read_csv(V/'expected/summary.csv',dtype={'study':str})
    s=s[(s.study.isin(set(hist)-{omit}))&(s.draws==1)&(s.method=='Coherence')]
    assert len(s)==5-int(bool(omit))
    return np.ceil(1000*abs(s.forecast-s.observed).max())/1000
def save(rows,name):
    pd.DataFrame(rows).to_csv(D/(name+'.csv'),index=False,float_format='%.12g',lineterminator='\n')
def digest(z):
    return hashlib.sha256(np.ascontiguousarray(z.round(10),dtype='<f8').tobytes()).hexdigest()
def decide(f,r):
    p=f['Gene'];n=p.shape[-1];c=f['Coherence'].mean()
    lo,hi=envelope(n,c,r)
    a=slab(p,lo,hi);m=slab(f['Main'],lo,hi)
    q=f['Projected']
    ok,counts,b,d=gate(q,[p,f['Main'],f['Stack']],lo,hi)
    rev=gate(p,[q],lo,hi)[0]
    act='adopt' if ok else ('reject' if rev else 'undecided')
    pool=lambda t:np.broadcast_to(t.mean(0),p.shape)
    g=dict(SafeGene=a,SafeMain=m,PoolGene=pool(p),PoolSafe=pool(a),Gated=q if ok else p)
    u=dict(n=n,center=c,radius=r,lo=lo,hi=hi,decision=act,certifiable_counts=int(counts.sum()),maxB=b[lo:hi+1].max(),maxA=d[lo:hi+1].max())
    for name,x,y in [('Gene',p,a),('Main',f['Main'],m)]:
        u['moved'+name]=int((abs(x-y).max(1)>EPS).sum())
        u['boundB'+name]=np.mean((x-y)**2)
        u['boundA'+name]=abs((x-y).mean(1)).mean()
    return g,u
def rankmetrics(p,y):
    k=int(y.sum());n=len(y)
    if k==0:return np.nan,0.,0.,np.nan
    auc=(rankdata(p,axis=1)@y-k*(k+1)/2)/(k*(n-k)) if k<n else np.nan
    ap=[];prec=[]
    for x in p:
        ind=np.argsort(-x);z=x[ind];s=y[ind].cumsum()
        ends=np.r_[z[1:]!=z[:-1],True];t=np.where(ends)[0]+1
        h=s[ends];ap.append(np.sum(np.diff(np.r_[0,h])*h/t)/k)
        cut=z[99];hi=x>cut;tie=x==cut
        prec.append((y[hi].sum()+(100-hi.sum())*y[tie].mean())/100)
    return np.mean(auc),np.mean(ap),np.mean(prec),np.mean(prec)*n/k
def score(p,y):
    auc,ap,prec,lift=rankmetrics(p,y)
    return dict(expected=p.mean()*len(y),brier=np.mean((p-y)**2),mae=abs(p.mean(1)-y.mean()).mean(),auc=auc,ap=ap,p100=prec,lift=lift,disp=np.var(p,axis=0).mean())
def run(e,design,f,ys=None):
    r=radius(e if design=='historic' else '')
    judgments=[];scores=[];proof=[];sensitivity=[]
    for i in range(24):
        meta=dict(study=e,design=design,draw=i+1)
        x={k:f[k][i] for k in baselines}
        g,u=decide(x,r)
        if ys is not None:
            y=ys[i].astype(float);meta.update(n=len(y),observed=int(y.sum()),rate=y.mean(),covered=int(u['lo']<=y.sum()<=u['hi']))
        judgments.append({**meta,**u})
        for k,p in {**x,**g}.items():
            proof.append(dict(**meta,method=k,digest=digest(p)))
            if ys is None:continue
            scores.append(dict(**meta,method=k,**score(p,y)))
        for w in [.05,.10,1.]:
            gg,uu=decide(x,w)
            for k in ['SafeGene','SafeMain','Gated']:
                z=gg[k];proof.append(dict(**meta,method=k+str(w),digest=digest(z)))
                if ys is not None:
                    sensitivity.append(dict(study=e,design=design,draw=i+1,method=k,radius=w,covered=int(uu['lo']<=y.sum()<=uu['hi']),decision=uu['decision'],brier=np.mean((z-y)**2),mae=abs(z.mean(1)-y.mean()).mean()))
    key=design+e
    if ys is None:
        save(judgments,'plan'+key);save(proof,'hash'+key);return
    if design!='historic':
        assert [t['digest'] for t in proof]==pd.read_csv(D/('hash'+key+'.csv')).digest.tolist()
    save(judgments,'decisions'+key);save(scores,'scores'+key);save(sensitivity,'widths'+key)
    s=pd.DataFrame(scores)
    for name in ['Gene','Main']:
        b=s[s.method==name].reset_index(drop=True)
        a=s[s.method=='Safe'+name].reset_index(drop=True)
        for metric,j in [('brier','B'),('mae','A')]:
            assert all(a[metric][i]-b[metric][i]<=-u['bound'+j+name]+EPS for i,u in enumerate(judgments) if u['covered'])
    return s
def summarize():
    out=[];cont=[]
    for path in sorted(D.glob('scores*.csv')):
        s=pd.read_csv(path)
        for h in [1,24]:
            x=s[s.draw<=h]
            for k,t in x.groupby('method'):
                m=dict(study=t.study.iloc[0],design=t.design.iloc[0],draws=h,method=k)
                out.append({**m,**t.drop(columns=['study','design','draw','method']).mean().to_dict()})
                for ref in ['Gene','Main','Stack','Ensemble','Projected']:
                    d=t.set_index('draw')[['brier','mae']]-x[x.method==ref].set_index('draw')[['brier','mae']]
                    cont.append(dict(**m,reference=ref,dB=d.brier.mean(),dA=d.mae.mean(),win=int((d<-EPS).all(axis=1).sum()),loss=int((d>EPS).all(axis=1).sum())))
    save(out,'summary');save(cont,'contrasts')
if __name__=='__main__':
    if sys.argv[1]=='historic':
        for e in hist:
            f={}
            for tag in ['','A','B']:
                with np.load(V/('work/forecasts'+tag+e+'.npz')) as z:
                    f.update({k:z[k] for k in z.files if k in baselines})
            s=run(e,'historic',f,np.load(V/('work/events'+e+'.npz'))['y'])
            for k in baselines:
                t=s[s.method==k];ref=pd.read_csv(V/('results/scores'+('A' if k=='Projected' else 'B' if k=='Stack' else '')+e+'.csv'))
                for col in ['auc','brier','mae']:assert np.allclose(t[col],ref[ref.method==k][col],atol=1e-10,rtol=0,equal_nan=True)
            print('checked',e,flush=True)
    summarize()
