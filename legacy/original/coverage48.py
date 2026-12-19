"""Patient archive experiments. Repeated partitions of each archive are deliberately dependent.
A histogram over the four possible block types makes exhaustive disjoint calculations feasible."""
from person48 import person
from statistics48 import kernels,inference,pairs
from scipy.stats import binom
from itertools import combinations_with_replacement
import numpy as np,pandas as pd
def lookup(m,P,Y):
 states=np.array(list(combinations_with_replacement(range(4),m)),int)
 encoder=(m+1)**np.arange(4)
 codes=encoder[states].sum(1)
 LUT=np.zeros((codes.max()+1,7))
 for i in range(0,len(codes),50):
  a=states[i:i+50]
  h=kernels(P[a],Y[a],only=True)['signed']
  g=h.mean(1)
  _,tv,mc,upper,leave=inference(h[:,None,:].repeat(2,axis=1),m)
  LUT[codes[i:i+50],:3]=np.stack([g,g*g-tv,upper],1)
  for j in range(m):LUT[codes[i:i+50],3+a[:,j]]=leave[:,0,j]-g
 return LUT,encoder
def test(m,J,n,p0,s,seed,loops=2500):
 P=np.array([.15,.15,.65,.65]);Y=np.array([.05,.65,.05,.65])
 if s=='reverse':P=P[::-1]
 if s=='high':P[:]=.95
 if s=='zero':P=np.full(4,.35)
 T,lookup_code=lookup(m,P,Y)
 rng=np.random.default_rng(seed)
 a,b=np.indices((7,7));w=binom.pmf(a,6,p0)*binom.pmf(b,6,p0)
 kind=lambda i,j:2*(i>=3).astype(int)+(i+j>=6)
 pi=np.bincount(kind(a,b).ravel(),weights=w.ravel(),minlength=4)
 raw=((P[:,None]-Y)**2+(P-Y[:,None])**2)/2
 u=raw-.5*(Y[:,None]-Y)**2
 r=pi@((P-pi@Y)**2);truth=pi@((raw-r)**2-(u-r)**2)@pi
 people=rng.binomial(1,p0,(loops,n))
 logs=[];delta=[]
 for j in range(J):
  I=rng.random((loops,n)).argsort(axis=1)
  V=np.take_along_axis(people,I,axis=1)
  i,l=V[:,:m*12].reshape(loops,m,2,6).sum(3).transpose(2,0,1)
  code=lookup_code[kind(i,l)].sum(1)
  logs.append(T[code,:3])
  d=np.zeros((loops,n))
  d[np.arange(loops)[:,None],I[:,:m*12]]=np.repeat(T[code[:,None],3+kind(i,l)],12,axis=1)
  delta.append(d)
 g,sq,jack=np.array(logs).transpose(2,1,0)
 t=g.mean(1);v=t*t-sq.mean(1);mc=g.var(1,ddof=1)/J;up=jack.mean(1)
 naive,noise,pv=person(g,np.stack(delta,axis=1))
 out=[]
 for tag,var in [('disjoint',v),('shuffleOnly',mc),('jack',up),('patient',pv),('naivePatient',naive+mc)]:
  good=var>1.e-16
  rad=1.96*np.sqrt(np.maximum(var,0))
  hit=(np.abs(t-truth)<=rad)&good
  out.append([n,m,J,p0,s,loops,truth,t.mean(),t.std(ddof=1),tag,var.mean(),1-good.mean(),hit.mean(),hit[good].mean(),np.mean((t>rad)&good),np.mean((t< -rad)&good)])
 return out
if __name__=='__main__':
 rows=[]
 for m,J,n in [(9,8,110),(11,16,140),(14,16,174),(16,8,195)]:
  for p,s in [(.30,'align'),(.5,'align'),(.5,'reverse'),(.3,'high'),(.45,'zero'),(.2,'align')]:
   rows+=test(m,J,n,p,s,48000+len(rows))
   print(m,p,s,rows[-3][-4:],flush=True)
 pd.DataFrame(rows,columns='n blocks partitions prevalence model runs truth estimate empiricalSD method meanVariance invalid coverage conditionalCoverage pos neg'.split()).to_csv('coverage48.csv',index=False)

