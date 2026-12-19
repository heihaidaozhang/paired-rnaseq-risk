"""Assess threshold, patient resampling, alternative pilots and mechanism. No raw input."""
import numpy as np,pandas as pd
from pathlib import Path as P
from functools import lru_cache
from scipy.special import expit,logit
from scipy.optimize import minimize
from mechanism51 import component
from analysis50 import scores
out=P('results');out.mkdir(exist_ok=True)
def vec(a,l):return a[[l+str(i) for i in range(4)]].to_numpy(dtype=float)
def split(a,b):
    # All six pairs have one complementary reference pair.
    i,j=np.triu_indices(4,1)
    x=((a[:,i]-b[:,j])**2+(a[:,j]-b[:,i])**2)/2
    d=(b[:,i]-b[:,j])**2/2
    u=x-d
    h=u[:,::-1]
    estimates=dict(raw=x,signed=u,positive=np.maximum(u,0),half=x-d/2,zero=0*x,pilotVariance=(a[:,i]-a[:,j])**2/2)
    loss={k:((v-h)**2).mean(1) for k,v in estimates.items()}
    gain=loss['raw']-loss['signed']
    return dict(**loss,meanP=a.mean(1),meanY=b.mean(1),meanBias=(a-b).mean(1),varY=b.var(1,ddof=1),risk=u.mean(1),direct=gain)
def save(df,name):df.to_csv(out/(name+'.csv'),index=False)
def new_rules(x):
    # Each source study receives equal weight. Cross pilots with other blocks, never their own outcome.
    @lru_cache(None)
    def fit(e,s,v):
        train=x[(x.study!=e)&(x.selection==s)&(x.validation==v)&(x.role=='fresh')]
        assert len(train) and e not in train.study.values
        w=(1/train.groupby('study').study.transform('size')).to_numpy()
        w=np.repeat(w,4);w/=w.sum()
        p=vec(train,'p').ravel()
        y=vec(train,'y');Y=((y.sum(1,keepdims=True)-y)/3).ravel()
        X=np.c_[np.ones(len(p)),logit(p.clip(1e-6,1-1e-6))]
        def obj(z):
            ll=X@z
            pen=z-np.array([0.,1.])
            f=w@(np.logaddexp(0,ll)-Y*ll)+.005*(pen@pen)
            g=X.T@(w*(expit(ll)-Y))+.01*pen
            return f,g
        z=minimize(obj,[0,1],method='BFGS',jac=True,tol=1e-9)
        assert np.max(abs(z.jac))<1e-6
        return w,p,Y,z.x,len(train),','.join(map(str,sorted(train.study.unique())))
    ans=[];details=[]
    for (e,s,v),g in x.groupby(['study','selection','validation']):
        p=vec(g,'p')
        w,src,y,z,n,names=fit(e,s,v)
        pw=np.exp(-.5*((p[:,:,None]-src)/.1)**2)*w
        kernel=(pw@y)/pw.sum(2)
        cal=expit(z[0]+z[1]*logit(p.clip(1e-6,1-1e-6)))
        w0,src0,y0,z0,_,_=fit(e,s,.05)
        anchor=expit(z0[0]+z0[1]*logit(p.clip(1e-6,1-1e-6)))
        details.append(dict(study=e,selection=s,validation=v,sources=names,trainingDraws=n,intercept=z[0],slope=z[1],sourceMean=w@y))
        for key,values in [('QL',p),('voomPilot',vec(g,'v')),('logistic',cal),('logistic05',anchor),('kernel',kernel),('halfConstant',0*p+.5),('sourceConstant',0*p+w@y),('DESeq2',vec(g,'s'))]:
            mask=np.isfinite(values).all(1)
            if mask.any():
                f=g.loc[mask].copy()
                f['model']=key
                f[[f'p{i}' for i in range(4)]]=values[mask]
                ans.append(f)
        if s==v==.05:
            f=g.copy();f['model']='voomOutcome';f[[f'y{i}' for i in range(4)]]=vec(f,'w');ans.append(f)
    save(pd.DataFrame(details),'calibration')
    return pd.concat(ans,ignore_index=True)
def stats(x):
    p,y=vec(x,'p'),vec(x,'y')
    a=split(p,y);t=component(p,y)
    diff=np.max(abs(a['direct']-t['gain']))
    print('mechanism maximum error',diff)
    assert diff<1e-12
    x=x[['study','role','draw','selection','validation','rows','model']].reset_index(drop=True)
    f=pd.concat([x,pd.DataFrame(a),pd.DataFrame(t)],axis=1)
    f['gain']=f.direct;f=f.drop(columns='direct')
    f['win']=f.gain>1e-14;f['loss']=f.gain< -1e-14
    return f
def summarize(f,group):
    cols='rows meanP meanY meanBias risk varY raw signed positive half zero pilotVariance gain variance fourth mixed biasSkew biasDependence coupling biasTotal intrinsic shiftSlope'.split()
    z=f.groupby(group)
    b=z[cols].mean()
    b['eligible']=z.size();b['wins']=z.win.sum();b['losses']=z.loss.sum()
    b['ties']=b.eligible-b.wins-b.losses
    return b.reset_index()
def contrast(f):
    # Matched thresholds, holding discovery selection fixed at 0.05.
    keys=['study','role','draw','model']
    a=f.query("selection==.05 and model!='voomOutcome'").set_index(keys+['validation'])
    z=a.xs(.05,level='validation');w=a.xs(.01,level='validation')
    diff=z[['gain','biasTotal','intrinsic','variance','fourth','mixed','coupling','biasSkew','biasDependence']]-w[z[['gain','biasTotal','intrinsic','variance','fourth','mixed','coupling','biasSkew','biasDependence']].columns]
    diff.columns=['delta'+k[0].upper()+k[1:] for k in diff]
    diff['strictGain']=w.gain;diff['mainGain']=z.gain
    diff['negativeToPositive']=((w.gain< -1.e-14)&(z.gain>1.e-14)).astype(int)
    diff['positiveToNegative']=((w.gain>1.e-14)&(z.gain< -1.e-14)).astype(int)
    save(diff.reset_index(),'threshold_draw')
    h=diff.groupby(['study','role','model'])
    j=h.mean();j['draws']=h.size()
    for k in ['negativeToPositive','positiveToNegative']:j[k]=h[k].sum()
    save(j.reset_index(),'threshold')
def resampling(f):
    a=f.query("role=='boot'").sort_values('draw').copy()
    a['replicate']=a.draw-1
    b=pd.concat([a[['replicate','distinct','betweenRepeat']].reset_index(drop=True),pd.DataFrame(split(vec(a,'p'),vec(a,'y')))],axis=1)
    fixed=pd.read_csv('cache/fixed.csv').query("study==154200 and draw==1")
    for l in 'py':np.testing.assert_allclose(vec(fixed,l),vec(a,l)[:1],atol=1e-10,rtol=0)
    save(b,'bootstrap')
    u=b.iloc[1:];v=u.direct
    assert len(v)==99
    save(pd.DataFrame([dict(observed=b.direct[0],reps=len(v),mean=v.mean(),median=v.median(),sd=v.std(),low=v.quantile(.025),high=v.quantile(.975),wins=sum(v>1.e-14),losses=sum(v< -1.e-14),meanUnique=u.distinct.mean(),meanShared=u.betweenRepeat.mean(),sharedFraction=(u.betweenRepeat>0).mean())]),'boot_summary')
def rotation(f):
    g=f.query("role=='fresh' and selection==.05 and validation==.05")
    v=pd.read_csv('cache/legacy.csv')
    z=[]
    for label,a in [('stored',v),('uniform',g)]:
        for e,b in a.groupby('study'):
            k=b[b.rows>0];s=split(vec(k,'p'),vec(k,'y'))
            z.append(dict(study=e,design=label,total=len(b),eligible=len(k),empty=len(b)-len(k),overlap=b.overlap.mean(),meanGain=s['direct'].mean(),medianGain=np.median(s['direct']),wins=sum(s['direct']>1.e-14),losses=sum(s['direct']< -1.e-14),zeroBetter=sum(s['zero']<s['signed'])))
    save(pd.DataFrame(z),'repartition')
def bio():
    d=pd.read_csv('cache/diagnostics.csv')
    z=[]
    for (study,role),a in d.groupby(['study','role']):
        for k in ['depth','depthSD','heterogeneity','immune','matrix','epithelial','interferon','bhHits']:
            u=a[[k,'y']]-a.groupby('draw')[[k,'y']].transform('mean')
            r=u[k].corr(u.y) if u[k].std()>0 and u.y.std()>0 else np.nan
            z.append(dict(study=study,role=role,measure=k,draws=a.draw.nunique(),blocks=len(a),centeredCorrelation=r))
    save(pd.DataFrame(z),'heterogeneity')
def main():
    f=pd.read_csv('cache/study.csv')
    roster=f[f.role!='boot']
    a=roster.groupby(['study','role','selection','validation']).rows
    save(a.agg(total='size',eligible=lambda r:sum(r>0),empty=lambda r:sum(r==0),medianRows='median').reset_index(),'eligibility')
    q=new_rules(roster[roster.rows>0])
    h=stats(q);save(h,'scores')
    group=['study','role','selection','validation','model']
    save(summarize(h,group),'averages')
    keys=['study','role','draw']
    g=h[h.model!='voomOutcome'];g=g[g.groupby(keys+['model']).gain.transform('size')==9]
    save(summarize(g,group),'matched')
    contrast(h)
    rotation(f);resampling(f);bio()
    print('PASS',len(h))
if __name__=='__main__':main()

