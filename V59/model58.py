"""Size-dependent calibrators trained only on the five historical development series."""
from jobs import *
from scipy.special import expit,logit
from scipy.optimize import minimize
from functools import lru_cache
import json
F=dict(np.load(b/'payload/frozen_source.npz'))
IL='IL17A IL17F IL19 IL36G DEFB4A CXCL1 CXCL2 CXCL8 CCL20 LCN2 PI3 S100A7 S100A8 S100A9'.split()
coef={k.term:np.array([float(y) for y in k[2:] if not pd.isna(y)]) for k in pd.read_csv(v55/'results/parameters.csv',float_precision='round_trip').query('omitted=="All"').itertuples(index=False)}
@lru_cache(None)
def mapping(e):
    lab=np.load(b/'payload/labels.npz')[e] if e in DEV else np.load(inputs(e)[0]/(e+'.npy'))
    assert len(lab)==n_d(e)[1]
    ok=~pd.Series(lab).duplicated(keep=False).to_numpy()
    return {g:j for j,g in enumerate(lab) if g and ok[j]}
@lru_cache(None)
def domain(e):
    a=REMOTE.get(e,e);ua,ut=mapping(a),mapping(e)
    si=np.array([i for i,g in enumerate(F['symbol']) if g in ua and g in ut and F['unique'][i]])
    assert len(si)>=2571
    ti,ai=[np.array([u[g] for g in F['symbol'][si]]) for u in (ut,ua)]
    return si,ti,ai,np.array([ua[g] for g in IL if g in ua])
def matrix(key,k=6):
    return np.fromfile(tmp/(key+'.bin')).reshape(k,-1)
def raw(e,ix):
    n,d=n_d(e);f=inputs(e)[0]/(e+'.bin')
    a=np.memmap(f,dtype='<f8' if e in ['145091','145092'] else '<i4',mode='r',shape=(2*n,d))
    z=a[np.r_[ix,n+ix]].astype(float)
    y=np.log2(z*1e6/z.sum(1,keepdims=True)+.5)
    return y[:6]-y[6:]
def features(e,ix,aux,ds='-',training=None):
    si,ti,ai,mid=domain(e); assert len(mid)>0
    a=REMOTE.get(e,e)
    s=F['sg'][si]
    d=raw(a,ix)
    v=d[:,ai]*s
    g=(v.mean(0)/np.sqrt((v.var(0,ddof=1)+.25)/6)).clip(-6,6)
    diag=(ix<20).mean() if e=='306437' else float(e in DEV[:2]+OLD[:2] or e not in D)
    p=F['p'][:,si];y=F['y'][:,si].astype(float);h=(y.sum(0)-y+.5)/14
    if training is not None:
        j=np.arange(len(si));pilot=(j+training-1)%14
        p=p[pilot,j];h=h[pilot,j]
    one=np.ones_like(p)
    f=dict(unit=one,pilot=logit(p).clip(-6,6)/2,hist=logit(h)/2,gene=one*(g/2),diag=one*(diag*2-1),
           marker=one*(d[:,mid].mean()/3),coh=one*((g>1).mean()-.5)*4)
    for name,extras in [('Gene',['gene']),('Main',['diag','marker','gene','coh'])]:
        f[name]=sum(c*f[k] for c,k in zip(coef[name],['unit','pilot','hist']+extras,strict=True))
    if aux!='-':
        z=matrix(aux)
        for k,u in [('QL',4),('Voom',5)]:
            f[k]=one*((z[u,ai]*s).clip(-12,12)/2)
    if ds!='-':f['DS']=one*((matrix(ds,1)[0,ai]*s).clip(-12,12)/2)
    return f
def labels(row):
    e=row.study;si,ti,*_=domain(e)
    if row.target=='V57':
        folder=v57/('private/new' if e in ADD else 'private')
        idx=0 if row.role.endswith('A') else 1 if row.role.endswith('B') else 2
        z=np.fromfile(folder/f'{e}_{row.assignment}.bin').reshape(3,8,-1)[idx,[3,2,6,5]][:,ti]
    else:z=matrix(row.target)[:4,ti]
    q=(z[0]<=.05)&(z[1]*F['sg'][si]>0)
    return dict(QL=q.astype(float),Voom=((z[2]<=.05)&(z[3]*F['sg'][si]>0)).astype(float),Effect=(q&(abs(z[1])>=1)).astype(float))
def rows(file='plan'):
    return pd.read_csv(file+'/roles.csv',dtype={'study':str,'auxiliary':str}).itertuples(index=False)
def setup():
    data=[];memo={}
    for r in rows():
        if r.study not in DEV:continue
        ix=perms(r.study)[r.assignment-1][:6]
        if r.aux not in memo:memo[r.aux]=features(r.study,ix,r.aux,r.ds,r.assignment)
        data.append((r.study,r.assignment,r.m,memo[r.aux],labels(r)['QL']))
    return data
def spec(k):
    base=['unit','pilot','hist'];ctx=['diag','marker','coh']
    if k.endswith('Short'):k=k[:-5]
    if k in ('Gene','Main'):return [k]
    if k=='History':return base
    if k.endswith('Shift'):return ['unit']
    if k.endswith('Cal'):return ['unit',k[:-3]]
    if k.endswith('Size'):return ['unit',k[:-4],'size','interaction']
    if k in ('GeneFit','MainFit','BlindFit'):return base+({'GeneFit':[],'MainFit':ctx,'BlindFit':ctx[1:]}[k])+['gene']
    if k.endswith('Short'):k=k[:-5]
    return base+(ctx if k.endswith('Plus') else [])+[k.replace('Plus','')]
def design(k,f,m):
    if k.endswith('Size'):
        h=np.log2(m/12)
        return [f['unit'],f[k[:-4]],f['unit']*h,f[k[:-4]]*h]
    return [f[j] for j in spec(k)]
def learn(k,data,m,exclude=None):
    s=[(e,j,n,x,y) for e,j,n,x,y in data if e!=exclude and (n==m or (m==0 and n<=12)) and (j<=3 or not k.endswith('Short'))]
    if not s:raise ValueError(k)
    xx=[];ww=[];yy=[];offset=[]
    for e,j,n,x,y in s:
        xx.append(np.column_stack(design(k,x,n)))
        ww.append(np.ones(len(y))/len(y)/len(s));yy.append(y)
        if k.endswith('Shift'):offset.append(x[k[:-5]])
    X=np.vstack(xx);w=np.concatenate(ww);y=np.concatenate(yy)
    off=np.concatenate(offset) if offset else 0.
    def objective(c):
        v=X@c+off
        return w@(np.logaddexp(0,v)-v*y)+.0005*c[1:]@c[1:], X.T@(w*(expit(v)-y))+.001*np.r_[0.,c[1:]]
    fit=minimize(objective,np.zeros(X.shape[1]),jac=True,method='BFGS',options={'gtol':1e-8})
    assert max(abs(fit.jac))<1e-6,(k,m,fit.message)
    return fit.x.tolist()
PRIMARY=['Gene','Main','GeneShift','MainShift','GeneCal','MainCal','GeneSize','MainSize','GeneFit','MainFit','BlindFit','History','QL','Voom','QLPlus','VoomPlus']
SHORT=['DSShort','DSPlusShort','QLShort','VoomShort','QLPlusShort','VoomPlusShort','MainCalShort','GeneCalShort','MainFitShort','GeneFitShort','BlindFitShort']
def estimate(data,exclude=None):
    table={}
    for k in PRIMARY[2:]+(SHORT if not exclude else []):
        if k.endswith('Size'):ms=[0]
        elif k.endswith('Short'):ms=[6,12]
        else:ms=[4,6,8,10,12] if not exclude else [6,12]
        for m in ms:table[f'{k}_{m}']=learn(k,data,m,exclude)
    return table
def predict(k,table,f,m):
    if k in ['Gene','Main']:return expit(f[k])
    tag=k+'_'+str(0 if k.endswith('Size') else m)
    d=design(k,f,m)
    return expit(sum(c*u for c,u in zip(table[tag],d,strict=True))+(f[k[:-5]] if k.endswith('Shift') else 0.))
def train():
    data=setup();t=estimate(data)
    cv=[]
    for hold in DEV:
        for k in ['MainCal','GeneCal']:
            for m in [6,12]:
                model={f'{k}_{m}':learn(k,data,m,hold)}
                v=[]
                for e,j,n,x,y in data:
                    if (e,n)!=(hold,m):continue
                    p=predict(k,model,x,n)
                    v.append([np.mean((p-y)**2),abs(p.mean()-y.mean())])
                brier,mae=np.mean(v,axis=0)
                cv.append(dict(hold=hold,method=k,m=m,brier=brier,mae=mae))
    save(cv,'results/calibration_cv.csv')
    P('results/coefficients.json').write_text(json.dumps(t,indent=2)+'\n',encoding='utf8',newline='\n')
    print('calibration complete',len(t),flush=True)
if __name__=='__main__':train()
