"""Run from package root in Python 3.11."""
from base import *
import numpy as np,pandas as pd
from scipy.special import logit,expit
from scipy.optimize import minimize
from scipy.stats import rankdata
R=P('results');W=P('work')
for d in [R,W,P('logs')]:d.mkdir(exist_ok=True)
def save(rows,name):pd.DataFrame(rows).to_csv(R/(name+'.csv'),index=False,float_format='%.13g',lineterminator='\n')
def dump(p,s):P(p).write_text(s,encoding='utf8',newline='\n')
def digest(x):return hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest()
def freeze_source():
    return {k:v for k,v in np.load(B/'payload/frozen_source.npz').items()}
F=freeze_source()
IL='IL17A IL17F IL19 IL36G DEFB4A CXCL1 CXCL2 CXCL8 CCL20 LCN2 PI3 S100A7 S100A8 S100A9'.split()
def source(si):
    p=F['p'][:,si];y=F['y'][:,si].astype(float)
    return p,(y.sum(0)-y+.5)/14
def layout(e,n):
    rng=np.random.default_rng(540000+int(e))
    if e in L:
        pat=r'^'+('M' if e=='306437' else '')+r'(\d+)Y0 '
        d={int(re.match(pat,s)[1]):np.array(s.split()[1:],int)-1 for s in (B/f'ext/bridge{e}.txt').read_text().splitlines() if re.match(pat,s)}
        return [(d[j],rng.choice(np.setdiff1d(np.arange(n),d[j]),6,replace=False)) for j in range(24)]
    return [(ix[:12],ix[12:18]) for ix in [rng.permutation(n) for _ in range(24)]]
def prepare(e,diagnosis='',folder='geo54/inputs'):
    old=e in L
    root=B/'ext' if old else P(folder)
    n,f=map(int,(root/(e+'.cfg')).read_text().split()[2:4])
    raw=np.memmap(root/(e+'.bin'),mode='r',dtype='<i4',shape=(2*n,f))
    labels=np.load(B/'payload/labels.npz')[e] if old else np.load(root/(e+'.npy'))
    assert n>=18 and len(labels)==f and raw.min()>=0
    valid=~pd.Series(labels).duplicated(keep=False).values
    ix={g:i for i,g in enumerate(labels) if g and valid[i]}
    si=np.array([i for i,g in enumerate(F['symbol']) if g in ix and F['unique'][i]])
    ti=np.array([ix[g] for g in F['symbol'][si]])
    assert len(si)>=.5*5141,(e,len(si))
    mid=[ix[g] for g in IL if g in ix];assert len(mid)>0
    if old:
        ref=np.load(B/f'work/map{e}.npz')
        assert np.array_equal(si,ref['si']) and np.array_equal(ti,ref['ti'])
    runs=layout(e,n);a=[];split=[]
    for draw,(test,aux) in enumerate(runs):
        assert len(np.unique(np.r_[test,aux]))==18 and len(test)==12
        u=raw[np.r_[aux,n+aux]].astype(float)
        x=np.log2(u*1e6/u.sum(axis=1,keepdims=True)+.5);d=x[:6]-x[6:]
        z=d[:,ti]*F['sg'][si]
        gene=(z.mean(0)/np.sqrt((z.var(0,ddof=1)+.25)/6)).clip(-6,6)
        if e=='306437':diag=np.mean(aux<20)
        elif old:diag=float(e in L[:2])
        else:
            assert diagnosis in ['P','A']
            diag=float(diagnosis=='P')
        a.append([diag,d[:,mid].mean(),(gene>1).mean(),*gene])
        split.append(dict(study=e,draw=draw+1,n=n,mapped=len(si),IL17genes=len(mid),testDigest=digest(np.array(test,'<i4')),auxDigest=digest(np.array(aux,'<i4')),overlap=len(set(test)&set(aux))))
    p,h=source(si)
    return dict(e=e,n=n,si=si,ti=ti,p=p,h=h,features=np.array(a),split=split,runs=runs)
def old_labels(x):
    e=x['e'];key='306437M' if e=='306437' else e
    d=pd.read_csv(B/f'replay/target{key}.tsv.gz',sep='\t')
    assert np.array_equal(x['si'],d.row.values-1)
    return d.iloc[:,1:].to_numpy().T.reshape(24,-1,len(d))[:,0].astype(float)
NAMES=['Source','Diagnosis','Marker','Bit1','Bit2','Gene','Coherence','Main','Fusion']
def feature(x,thresholds,train=False):
    p,h=x['p'],x['h'];k=p.shape[1];a=x['features']
    if train:
        # Cyclic pilot subsampling uses every gene and assignment once.
        ii,jj=np.indices((24,k));idx=((ii+jj)%14,jj)
        v=p[idx];t=h[idx];ax=a[:,3:]
        shape=lambda u:np.broadcast_to(u[:,None],v.shape)
    else:
        v=np.broadcast_to(p,(24,14,k));t=np.broadcast_to(h,v.shape)
        ax=np.broadcast_to(a[:,None,3:],v.shape)
        shape=lambda u:np.broadcast_to(u[:,None,None],v.shape)
    b=np.clip(logit(v),-6,6)/2;history=logit(t)/2
    dg=shape(2*a[:,0]-1);mark=shape(a[:,1]/3);co=shape((a[:,2]-.5)*4);gene=ax/2
    base=[np.ones_like(b),b,history]
    out=dict(Source=base,Diagnosis=base+[dg],Marker=base+[mark],Gene=base+[gene],Coherence=base+[co])
    for level in [1,2]:
        code=np.searchsorted(thresholds[level],a[:,2],side='right')
        out['Bit'+str(level)]=base+[shape((code==j).astype(float)) for j in range(1,2**level)]
    out['Main']=base+[dg,mark,gene,co];out['Fusion']=out['Main']+[gene*co,b*co]
    return out
def fit(train):
    th={l:np.quantile(np.concatenate([x['features'][:,2] for x in train]),np.arange(1,2**l)/2**l) for l in (1,2)}
    arrays=[feature(x,th,True) for x in train]
    y=np.concatenate([x['y'].ravel() for x in train]);w=np.concatenate([np.full(x['y'].size,1/len(train)/x['y'].size) for x in train])
    co={}
    for name in NAMES:
        X=np.concatenate([np.column_stack([v.ravel() for v in a[name]]) for a in arrays])
        def objective(c):
            s=X@c
            return w@(np.logaddexp(0,s)-s*y)+.0005*c[1:]@c[1:],X.T@(w*(expit(s)-y))+.001*np.r_[0.,c[1:]]
        u=minimize(objective,np.zeros(X.shape[1]),jac=True,method='BFGS',options={'gtol':1e-8})
        assert np.linalg.norm(u.jac)<2e-7,(name,u.message,u.jac)
        co[name]=u.x
    return th,co
def predict(x,th,co):
    a=feature(x,th)
    result={'Frozen':np.broadcast_to(x['p'],a['Source'][0].shape),'History':np.broadcast_to(x['h'],a['Source'][0].shape)}
    for name,vec in co.items():
        result[name]=expit(sum(v*b for v,b in zip(a[name],vec)))
    result['Ensemble']=sum(result[t] for t in ['Diagnosis','Marker','Gene','Coherence'])/4
    return result