"""Design-based evaluation. The last two axes index partitions and disjoint patient blocks."""
from itertools import combinations
from functools import lru_cache
from scipy.sparse import csr_matrix
from math import factorial
from pathlib import Path
import pandas as pd,numpy as np
from sensitivity47 import symmetric,calculate
from risks47 import ref
from design48 import studies
from moments47 import polynomial,evaluate
def C(n,k):return factorial(n)//factorial(k)//factorial(n-k)
def pairs(m,r=2):return np.array(list(combinations(range(m),r)))
def scores(p,y):
 m=p.shape[-1];I=pairs(m)
 J=np.stack([np.setdiff1d(np.arange(m),s) for s in I])
 B,D=symmetric(p[...,I],y[...,I])
 H=ref(p[...,J],y[...,J])
 U=B-D
 return H,{'raw':B,'signed':U,'plus':np.maximum(U,0),'zero':B*0,'half':B-.5*D,'varP':.5*np.diff(p[...,I],axis=-1)[...,0]**2}
@lru_cache(None)
def matrix(m):
 A=pairs(m,4)
 bits=(1<<A).sum(1)
 M=csr_matrix((bits[:,None]&bits)==0,dtype=float)/C(m-4,4)
 Z=csr_matrix(((bits[:,None]&(1<<np.arange(m)))==0).T,dtype=float)/C(m-1,4)
 assert np.allclose(M.sum(1),1) and np.allclose(Z.sum(1),1)
 return A,M,Z
def kernels(p,y,ks=(2,),only=False):
 # All six edges of each quadruple. The reversed list selects the complementary edge.
 A=matrix(p.shape[-1])[0];E=A[:,pairs(4)]
 B,D=symmetric(p[...,E],y[...,E]);U=B-D
 H=U[...,::-1]
 if only:return {'signed':(D*(2*(B-H)-D)).mean(-1)}
 raw=(B-H)**2
 out={'signed':(raw-(U-H)**2).mean(-1),'half':(raw-(B-D/2-H)**2).mean(-1),
      'plus':(raw-(np.maximum(U,0)-H)**2).mean(-1),'zero':(raw-H**2).mean(-1),
      'risk':U.mean(-1),'noise':D.mean(-1),'vsZero':(H**2-(U-H)**2).mean(-1)}
 # Two edges have both, one or no vertices in common.
 def terms(t):
  a=(t*t).mean(-1);c=(t*t[...,::-1]).mean(-1);b=(6*t.mean(-1)**2-a-c)/4
  return np.stack([a,b,c],-1)
 x=terms(B)-terms(U)
 v=2*(D*H).mean(-1)
 for k in ks:
  w=np.array([2,4*(k-2),(k-2)*(k-3)])/(k*(k-1))
  out['k'+str(k)]=(x*w).sum(-1)-v
 assert np.allclose(out['signed'],out['k2'],rtol=1.e-9,atol=1.e-13)
 return out
def inference(h,m):
 A,M,Z=matrix(m);g=h.mean(-1);J=g.shape[-1];avg=g.mean(-1)
 h2=h.reshape(-1,len(A))
 sq=((M@h2.T).T*h2).mean(1).reshape(g.shape).mean(-1)
 tot=avg**2-sq;mc=g.var(-1,ddof=1)/J
 # delete each complete block. Average single-partition jackknife variances.
 leave=(Z@h2.T).T.reshape(g.shape+(m,))
 upper=(m-1)*((leave-g[...,None])**2).mean((-1,-2))
 return avg,tot,mc,upper,leave
def run(e,ep):
 z=np.load('blocks'+e+'.npz');p=z['P'];y=z[ep];J,m=p.shape
 H,t=scores(p,y);base=(t['raw']-H)**2
 rows=[];effects=[];actual=[];delrows=[]
 for key,x in t.items():
  loss=(x-H)**2;g=base-loss
  rows.append([e,ep,key,J,m,int(z['discoveries']),p.mean(),y.mean(),y.std(),H.mean(),(H<0).mean(),x.mean(),(x<0).mean(),loss.mean(),g.mean(),100*g.mean()/base.mean() if base.mean() else np.nan,(g>0).mean(),(g<0).mean(),*np.quantile(np.abs(x-H),[.5,.95]),x[0,0],H[0,0],g[0,0]])
 ks=range(2,m-1)
 a=kernels(p,y,ks);pol=polynomial()
 for key,h in a.items():
  val,tv,mc,jack,loo=inference(h,m)
  se=np.sqrt(tv) if tv>0 else np.nan
  if key in t:assert abs(val-(base-(t[key]-H)**2).mean())<2.e-13
  if key in ('signed','risk'):
   x=evaluate(p,y,pol['gain' if key=='signed' else key])
   assert np.allclose(x,[val,tv,mc],rtol=1.e-6,atol=3.e-13)
  effects.append([e,ep,key,val,tv,tv-mc,mc,se,np.sqrt(mc),val-1.96*se,val+1.96*se,np.sqrt(jack),val-1.96*np.sqrt(jack),val+1.96*np.sqrt(jack),h[0].mean(),loo[0].min(),loo[0].max()])
  if key=='signed':
   L=np.load('layout'+e+'.npz');ids=L['A']
   for i in range(m):
    delrows.append([e,ep,i+1,h[0].mean(),loo[0,i],loo[0,i]-h[0].mean()])
   # For an individual excluded from all estimand contrasts, drop the block containing them.
   # If already unused keep full partition. This is an influence diagnostic, not a patient CI.
   for j in sorted(set(range(studies[e][0]))-set(L['D'])):
    hit=(ids==j).any(-1);u=np.where(hit.any(-1),loo[np.arange(J),hit.argmax(-1)],h.mean(-1))
    actual.append([e,ep,j,hit.sum(),u.mean(),u.mean()-val])
  if key.startswith('k'):
   k=int(key[1:]);test=len(pairs(m,k))
   # Independent direct calculation over every assignment of k evaluation blocks.
   # Identity for the signed estimate using sums, including the two-block case.
   def f(a):
    v=p[:,a];w=y[:,a];n=a.shape[1]
    raw=(v*v+w*w).mean(-1)-2*(v.sum(-1)*w.sum(-1)-(v*w).sum(-1))/(n*(n-1))
    return raw,raw-w.var(-1,ddof=1)
   I=pairs(m,k);R=np.stack([np.setdiff1d(np.arange(m),s) for s in I])
   b,u=f(I);r=f(R)[1]
   assert np.max(np.abs(((b-r)**2-(u-r)**2).mean(1)-h.mean(1)))<2.e-12
 adapt=[[e,ep]+r for r in calculate(p,y)]
 return rows,effects,adapt,delrows,actual
def main():
 tables=[('scores','method J m discoveries pilot rate sdY meanH negH estimate negative mse gain percent win lose medAE q95AE first firstH firstGain'),
 ('effects','method estimate varTotal varPatient varMC se MCse low high jackSE jackLow jackHigh first firstMin firstMax'),
 ('adaptive','method weight mse pct gain MCse'),('omitblock','block full omitted change'),('omitperson','index appearances estimate change')]
 result=[run(e,ep) for e in studies for ep in ('edgeR','voom')]
 for i,(k,title) in enumerate(tables):
  z=pd.DataFrame([r for a in result for r in a[i]],columns=['study','endpoint']+title.split())
  z.to_csv(k+'48.csv',index=False)
  if i==1:print(z[(z.endpoint=='edgeR')&z.method.isin(['risk','noise','signed','vsZero','plus','half'])].to_string(index=False))
if __name__=='__main__':main()
