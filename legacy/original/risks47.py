"""Distinct-block reference. Estimation and reference sets never intersect within a contrast."""
import numpy as np,pandas as pd
from pathlib import Path
from itertools import permutations
def ref(p,y):
 m=p.shape[-1]
 assert m>=3
 off=lambda a,b:(a.sum(-1)*b.sum(-1)-(a*b).sum(-1))/(m*(m-1))
 return (p*p).mean(-1)-2*off(p,y)+off(y,y)
def estimates(p1,p2,y1,y2):
 b=(p1-y2)**2;c=(p2-y1)**2;d=(y1-y2)**2/2;s=b-d
 r=(b+c)/2;u=r-d
 return {'Raw':b,'Signed':s,'Projected':np.maximum(0,s),'RawBoth':r,'SignedBoth':u,'ProjectedBoth':np.maximum(0,u)}
def calc(key,p,y):
 J,m=p.shape;ii,jj=np.array(list(permutations(range(m),2))).T
 idx=np.stack([np.setdiff1d(np.arange(m),[i,j]) for i,j in zip(ii,jj)])
 h=ref(p[:,idx],y[:,idx]);v=estimates(p[:,ii],p[:,jj],y[:,ii],y[:,jj])
 out=[]
 for name,a in v.items():
  comp=v['RawBoth'] if name.endswith('Both') else v['Raw']
  loss=(a-h)**2;baseline=(comp-h)**2
  delta=(baseline-loss).mean(1);se=delta.std(ddof=1)/np.sqrt(J)
  out.append([*key,m,J,name,a[0,0],h[0,0],loss[0,0],baseline[0,0],a.mean(),h.mean(),loss.mean(),baseline.mean(),delta.mean(),se,100*(1-loss.mean()/baseline.mean()) if baseline.mean()>0 else np.nan,(delta>0).mean(),(a<0).mean(),(h<0).mean(),(loss<baseline).mean()])
 return out
def main():
 rows=[]
 for e in ('14520','275647'):
  f=Path('blocks'+e+'.npz')
  if not f.exists():continue
  d=np.load(f)
  for ep in ('t','edgeR','voom'):
   if ep not in d:continue
   for model,p in [('pilot',d['P']),('constant',np.full_like(d['P'],.5))]:
    rows+=calc([e,ep,model],p,d[ep])
 z=pd.DataFrame(rows,columns='study endpoint model blocks permutations method first firstH firstMSE firstRawMSE mean H mse rawMSE improvement MCse percent winPerm negative negativeH win'.split())
 z.to_csv('risk47.csv',index=False)
 print(z[(z.model=='pilot')][['study','endpoint','method','first','firstH','mean','H','mse','improvement','MCse','percent','win','negative']].round(7).to_string(index=False))
if __name__=='__main__':main()
