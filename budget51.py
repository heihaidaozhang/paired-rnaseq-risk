"""Use exactly the same b spent blocks and reference for fixed and learned rules."""
import numpy as np,pandas as pd
from itertools import combinations
from math import comb
from functools import lru_cache
from pathlib import Path as P
from analysis50 import edges,scores,train,terms,theory,estimate
out=P('results');out.mkdir(exist_ok=True)
@lru_cache(None)
def sets(n,k):return np.array(list(combinations(range(n),k)),dtype=np.int16)
def masks(i):return np.left_shift(1,i.astype('int32')).sum(1)
def subset(p,y,ix):
    a,b=p[ix],y[ix];n=ix.shape[1]
    raw=(a**2+b**2).mean(1)-2*(a.sum(1)*b.sum(1)-(a*b).sum(1))/(n*(n-1))
    d=b.var(1,ddof=1)
    return raw,d,a.var(1,ddof=1)
def overlap_weights(k):
    return np.array([(k-2)*(k-3),4*(k-2),2],float)/(k*(k-1))
def moments(p,y,ix):
    t=ix.shape[1];i,j=sets(t,2).T
    a,b=p[ix],y[ix]
    B=((a[:,i]-b[:,j])**2+(a[:,j]-b[:,i])**2)/2
    D=(b[:,i]-b[:,j])**2/2
    mat=np.eye(t)[i]+np.eye(t)[j]
    def mix(A,H):
        same=(A*H).sum(1)
        one=((A@mat)*(H@mat)).sum(1)-2*same
        dis=A.sum(1)*H.sum(1)-one-same
        return np.stack([dis/comb(t-2,2),one/(2*(t-2)),same],axis=1)/len(i)
    return mix(B,D),mix(D,D)
def fit_parameters(p,y,t,k):
    ix=sets(len(p),t)
    bd,dd=moments(p,y,ix)
    w=overlap_weights(k)
    numer=bd@w-bd[:,0]+dd[:,0]
    denom=dd@w
    lam=np.divide(numer,denom,out=np.zeros(len(ix)),where=denom>1.e-14).clip(0,1)
    signs=(2*numer-denom>1e-14).astype(float)
    a=np.zeros((2,1<<len(p)))
    a[:,masks(ix)]=lam,signs
    if t==4 and k==2:
        for j in range(min(3,len(ix))):
            z=ix[j];l=train(p[z],y[z])[0]
            if denom[j]>1.e-12:assert abs(lam[j]-l)<1.e-8
            assert abs(2*numer[j]-denom[j]-theory(terms(p[z],y[z]),2))<1.e-12
    return a
def compare(p,y,b):
    n=len(p);ix=sets(n,b);full=(1<<n)-1
    mask=masks(ix)
    rest=np.nonzero((mask[:,None]&(1<<np.arange(n)))==0)[1].reshape(len(ix),n-b)
    ref,dr,_=subset(p,y,rest);H=ref-dr
    B,D,pv=subset(p,y,ix);U=B-D
    vals={'raw':B,'signed':U,'positive':np.maximum(0,U),'half':B-.5*D,'zero':0*B,'pilotVariance':pv}
    base={key:np.mean((v-H)**2) for key,v in vals.items()}
    for key,v in base.items():yield dict(b=b,t=0,k=b,rule=key,loss=v,vsRaw=base['raw']-v,vsPositive=base['positive']-v,varianceSaving=0.,meanWeight=np.nan,assignments=len(ix))
    for t in range(4,b-1,2):
        k=b-t
        par=fit_parameters(p,y,t,k)
        Bk,Dk,_=subset(p,y,sets(n,k))
        bd=np.zeros((2,1<<n));bd[:,masks(sets(n,k))]=Bk,Dk
        local=sets(b,t)
        tot=np.zeros((4,2))
        for j in range(0,len(ix),256):
            q=ix[j:j+256]
            trainmask=(1<<q.astype('int32'))[:,local].sum(2)
            testmask=trainmask^mask[j:j+256,None]
            weights=par[:,trainmask]
            a=bd[0,testmask][None]-weights*bd[1,testmask][None]
            z=H[j:j+256,None]
            split=((a-z)**2).mean(2)
            avg=((a.mean(2)-z.T)**2)
            saving=a.var(2)
            assert np.max(abs(split-avg-saving))<1e-12
            tot+=np.stack([split,avg,saving,weights.mean(2)]).sum(2)
        for i,rule in enumerate(['weight','sign']):
            split,avg,saving,w=tot[:,i]/len(ix)
            for method,v in [('split',split),('averaged',avg)]:
                yield dict(b=b,t=t,k=k,rule=rule+'_'+method,loss=v,vsRaw=base['raw']-v,vsPositive=base['positive']-v,varianceSaving=saving if method=='averaged' else 0.,meanWeight=w,assignments=len(ix)*len(local))
def main():
    f=pd.read_csv('cache/fixed.csv')
    rows=[]
    for r in f.itertuples():
        p,y=[np.array([getattr(r,l+str(i)) for i in range(r.m)]) for l in 'py']
        for b in [6,8,10]:
            if b>r.m-2:continue
            for v in compare(p,y,b):rows.append(dict(study=r.study,partition=r.draw,**v))
        print(r.study,r.draw,flush=True)
    x=pd.DataFrame(rows)
    x.to_csv(out/'budget_partition.csv',index=False)
    z=x.groupby(['study','b','t','k','rule']).agg(loss=('loss','mean'),vsRaw=('vsRaw','mean'),vsPositive=('vsPositive','mean'),saving=('varianceSaving','mean'),weight=('meanWeight','mean'),partitions=('partition','size'),betterPositive=('vsPositive',lambda v:sum(v>1e-14)),rolesPerPartition=('assignments','first')).reset_index()
    z.to_csv(out/'budget_summary.csv',index=False)
if __name__=='__main__':main()

