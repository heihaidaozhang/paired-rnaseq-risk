"""Polynomial distinct-index averages using products of power sums. Independent of subset implementation."""
from functools import lru_cache
from fractions import Fraction
from collections import defaultdict
from pathlib import Path
import numpy as np,pandas as pd
def polynomial():
 import sympy as sp
 a,b,c,d,e,f,g,h=sp.symbols('p1 y1 p2 y2 p3 y3 p4 y4')
 S=(a-c)**2/2+(a-b)*(c-d)
 W=(e-g)**2/2+(e-f)*(g-h)
 D=(b-d)**2/2
 H=(S+D-W)**2-(S-W)**2
 def compress(u):
  t=defaultdict(Fraction)
  for ix,w in sp.Poly(u,a,b,c,d,e,f,g,h).terms():
   key=tuple(sorted(i for i in zip(ix[::2],ix[1::2]) if i!=(0,0)))
   t[key]+=Fraction(int(w.p),int(w.q))
  return {k:v for k,v in t.items() if v}
 return dict(gain=compress(H),risk=compress(S))
def square(poly):
 x=defaultdict(Fraction)
 for a,u in poly.items():
  for b,v in poly.items():x[tuple(sorted(a+b))]+=u*v
 return {k:v for k,v in x.items() if v}
def evaluate(P,Y,poly):
 p=P.astype(np.longdouble);y=Y.astype(np.longdouble);m=p.shape[-1]
 @lru_cache(None)
 def power(a):return (p**a[0]*y**a[1]).sum(-1)
 @lru_cache(None)
 def F(key):
  if not key:return 1
  k=len(key);assert k<=m
  a=key[0];rest=key[1:]
  x=power(a)*F(rest)
  for j,b in enumerate(rest):
   z=(a[0]+b[0],a[1]+b[1])
   x=x-F(tuple(sorted(rest[:j]+rest[j+1:]+(z,))))
  return x/(m-k+1)
 def avg(t):return sum((np.longdouble(u.numerator)/u.denominator)*F(k) for k,u in t.items())
 v=avg(poly);s=avg(square(poly))
 return float(v.mean()),float(v.mean()**2-s.mean()),float(v.var(ddof=1)/len(v))
def run():
 f=pd.read_csv('variance47.csv');q=polynomial();out=[]
 for row in f.itertuples():
  d=np.load('blocks%d.npz'%row.study);h=q[row.quantity]
  z=evaluate(d['P'],d[row.endpoint],h)
  err=np.max(abs(np.array(z)-[row.estimate,row.totalVar,row.MCvar]))
  assert err<2.e-12
  out.append([row.study,row.endpoint,row.quantity,len(h),len(square(h)),*z,err])
 pd.DataFrame(out,columns='study endpoint functional terms squareTerms value variance mcvar error'.split()).to_csv('moments47.csv',index=False)
 print('PASS moment identities',len(out),max(a[-1] for a in out))
if __name__=='__main__':run()
