"""Paired negative-binomial patient simulation. Full participant resampling, no count data from GEO."""
import os,sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy.special import expit,stdtr
from itertools import combinations
from functools import lru_cache
from scipy.stats import t
G=32
def diff(rng,n,hetero,strength):
    # Half the features change, with subject-specific exposure and response.
    # NB mean mu and variance mu + 0.18*mu^2. Library size is known in this model.
    mu=np.geomspace(20.,240.,G)
    u=rng.normal(0,.32,(n,1))
    shared=rng.normal(size=(n,1))
    effect=strength*np.r_[np.ones(G//2),np.zeros(G//2)]
    mu0=mu*np.exp(u+rng.normal(0,.25,(n,G)))
    mu1=mu0*np.exp(effect+shared*hetero*np.linspace(.6,1.3,G))
    lib=np.exp(rng.normal(0,.16,(2,n,1)))
    y=[np.log((rng.negative_binomial(1/.18,1/(1+.18*v*l))+.5)/l) for v,l in zip([mu0,mu1],lib)]
    return (y[1]-y[0]).astype(np.float64)
def block(data):
    x=data.reshape(-1,12,G)
    def score(v):
        return v.mean(1)*np.sqrt(v.shape[1])/np.maximum(v.std(1,ddof=1),1e-9)
    # Fixed positive list of all G candidates, no discovery selection.
    z=score(x)
    q=2*stdtr(11,-abs(z))
    keep=np.sort(q,axis=1)<=np.arange(1,G+1)*.05/G
    threshold=(keep*np.arange(1,G+1)).max(axis=1)*.05/G
    y=((q<=threshold[:,None])&(z>0)).mean(axis=1)
    p=expit(-2.9197880475487454+.7340060990725358*score(x[:,:6]).clip(-12,12)).mean(1)
    return p,y
def truth(seed,het,amp):
    rng=np.random.default_rng(seed)
    tot=[]
    for _ in range(50):
        p,y=block(diff(rng,12*1600,het,amp))
        p=p.reshape(-1,4);y=y.reshape(-1,4)
        b=((p[:,0]-y[:,1])**2+(p[:,1]-y[:,0])**2)/2
        d=(y[:,0]-y[:,1])**2/2
        h=(p[:,2]-p[:,3])**2/2+(p[:,2]-y[:,2])*(p[:,3]-y[:,3])
        tot.extend(d*(2*(b-h)-d))
    return np.mean(tot),np.std(tot,ddof=1)/np.sqrt(len(tot))
@lru_cache(None)
def masks(m):
    pairs=np.array(list(combinations(range(m),2)))
    keep=np.ones((m+1,len(pairs)),float)
    for i in range(m):keep[i+1,(pairs==i).any(1)]=0
    a=(1<<pairs).sum(1)
    W=((a[:,None]&a)==0).astype(float)
    return pairs.T,keep,W
def stat(p,y,m):
    (i,j),keep,W=masks(m)
    p=p.reshape(-1,m);y=y.reshape(-1,m)
    B=.5*((p[:,i]-y[:,j])**2+(p[:,j]-y[:,i])**2)
    D=.5*(y[:,i]-y[:,j])**2
    U=B-D
    # Sum over all ordered disjoint edges, separately after deleting each block.
    # The first term depends only on the first edge.
    same=((2*B-D)*D)@keep.T/keep.sum(1)
    cross=(D[:,None,:]*keep[None,:,:])@W
    numer=(cross*U[:,None,:]*keep[None,:,:]).sum(2)
    den=((keep@W)*keep).sum(1)
    if m==4:return same[:,0]-2*numer[:,0]/den[0],None
    h=same-2*numer/den
    s=np.sqrt((m-1)*((h[:,1:]-h[:,0,None])**2).mean(1))
    return h[:,0],s
def test(arch,B,m,rng):
    n=12*m
    inds=np.vstack([np.arange(n),rng.integers(n,size=(B,n))])
    g,s=stat(*block(arch[inds]),m)
    v=g[0];se=s[0]
    l,u=np.quantile(g[1:],[.025,.975])
    r=t.ppf(.975,m-1)*se
    ok=s[1:]>1e-10
    student=(np.nan,np.nan)
    if ok.mean()>=.9 and se>1.e-10:
        low,high=np.quantile((g[1:][ok]-v)/s[1:][ok],[.025,.975])
        student=(v-high*se,v-low*se)
    sub=m//2
    # Without replacement inside an archive. Finite-size scaling assumes a linear first projection.
    ii=rng.random((B,n)).argsort(1)[:,:sub*12]
    h,_=stat(*block(arch[ii]),sub)
    a,b=np.quantile((h-v)*np.sqrt(sub/(m-sub)),[.025,.975])
    return v,{'jackNormal':(v-1.96*se,v+1.96*se),'jackT':(v-r,v+r),
              'percentile':(l,u),'studentized':student,'subsample':(v-b,v-a)}
def scenario(i,reps=300,B=99):
    m,hetero,amp=list(__import__('itertools').product([8,12],[.1,.65],[.25,.70]))[i]
    rng=np.random.default_rng([50,712,i])
    target,mc=truth(930+i,hetero,amp)
    rows=[]
    for j in range(reps):
        v,intervals=test(diff(rng,m*12,hetero,amp),B,m,rng)
        for key,(lo,hi) in intervals.items():
            good=np.isfinite(lo+hi) and hi-lo>1.e-10
            rows.append([key,v,good,good and lo<=target<=hi,hi-lo if good else np.nan,good and lo>0,good and hi<0])
    ans=[]
    for key,g in pd.DataFrame(rows,columns='rule estimate good hit width pos neg'.split()).groupby('rule'):
        ans.append(dict(scenario=i,patients=m*12,heterogeneity=hetero,logEffect=amp,reps=reps,resamples=B,method=key,target=target,truthMCse=mc,meanEstimate=g.estimate.mean(),sd=g.estimate.std(),unavailable=1-g.good.mean(),coverage=g.hit.mean(),conditional=g.hit.sum()/max(1,g.good.sum()),medianWidth=g.width.median(),pos=g.pos.mean(),neg=g.neg.mean()))
    print('Scenario',i,'complete',flush=True)
    return ans
if __name__=='__main__':
    Path('results').mkdir(exist_ok=True)
    table=[]
    for i in range(8):
        table.extend(scenario(i))
    pd.DataFrame(table).to_csv('results/nb.csv',index=False)



