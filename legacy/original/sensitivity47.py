"""Secondary, developed after liver results. Training and evaluation use disjoint blocks."""
from risks47 import *
from itertools import combinations
def symmetric(p,y):
 b=((p[...,0]-y[...,1])**2+(p[...,1]-y[...,0])**2)/2
 d=(y[...,0]-y[...,1])**2/2
 return b,d
def calculate(p,y):
 # Sample 32 role assignments per partition. Use 4 training blocks, two test, rest reference.
 m=p.shape[1];rng=np.random.default_rng([4702,m])
 ix=rng.random((len(p),32,m)).argsort(2)
 x=p[np.arange(len(p))[:,None,None],ix];z=y[np.arange(len(y))[:,None,None],ix]
 left=np.array(list(combinations(range(4),2)));right=np.array([np.setdiff1d(np.arange(4),a) for a in left])
 g,h=symmetric(x[:,:,left],z[:,:,left]);u,v=symmetric(x[:,:,right],z[:,:,right])
 num=((g-u+v)*h).mean(2);den=(h*h).mean(2)
 w=np.divide(num,den,out=np.zeros_like(num),where=den>0).clip(0,1)
 B,D=symmetric(x[:,:,4:6],z[:,:,4:6]);H=ref(x[:,:,6:],z[:,:,6:]) if m>8 else np.subtract(*symmetric(x[:,:,6:],z[:,:,6:]))
 M=(B-H)**2
 res=[]
 for name,t in [('raw',0.),('quarter',.25),('half',.5),('threeQ',.75),('full',1.),('learn4',w)]:
  E=(B-t*D-H)**2;d=(M-E).mean(1)
  res.append([name,np.mean(t),E.mean(),100*(1-E.mean()/M.mean()),d.mean(),d.std(ddof=1)/len(p)**.5])
 return res
def tails(p,y):
 m=p.shape[1];idx=np.array(list(combinations(range(m),2)))
 j=np.stack([np.setdiff1d(np.arange(m),a) for a in idx])
 B,D=symmetric(p[:,idx],y[:,idx]);H=ref(p[:,j],y[:,j])
 Q=np.mean(D*D);T=np.mean((B-H)*D)
 vals=[]
 for k,w in [('raw',0.),('half',.5),('full',1.),('fittedSame',np.clip(T/max(Q,1.e-20),0,1))]:
  v=np.abs(B-w*D-H)
  vals.append([k,w,Q,T,v.mean(),*np.quantile(v,[.5,.9,.95,.99]),v.max(),np.mean(v*v)])
 return vals
if __name__=='__main__':
 results=[];details=[]
 for e in ['14520','275647']:
  if not Path('blocks'+e+'.npz').exists():continue
  d=np.load('blocks'+e+'.npz')
  for ep in ('t','edgeR','voom'):
   if ep not in d:continue
   p,y=d['P'],d[ep]
   results.extend([[e,ep]+a for a in calculate(p,y)])
   details.extend([[e,ep]+a for a in tails(p,y)])
 for rows,name,col in [(results,'adaptive','method lambdaMean mse pct gain mcse'),(details,'tails','method weight Q T mae median q90 q95 q99 maximum mse')]:
  a=pd.DataFrame(rows,columns=['study','endpoint']+col.split());a.to_csv(name+'47.csv',index=False)
  print(a.round(6).to_string(index=False))
