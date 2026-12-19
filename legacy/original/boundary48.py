"""Post-lock controls. A positive number means signed subtraction beats the particular alternative."""
from statistics48 import *
from extend48 import studies
def evaluate_one(p,y):
 J,m=p.shape
 A=matrix(m)[0];E=A[:,pairs(4)]
 r,d=symmetric(p[...,E],y[...,E]);u=r-d
 v=.5*np.diff(p[...,E],axis=-1)[...,0]**2
 def inner(x):
  b=(x*x).mean(-1);c=(x*x[...,::-1]).mean(-1)
  return np.stack([b,(6*x.mean(-1)**2-b-c)/4,c],-1)
 rows=[]
 for name,t in [('zero',np.zeros_like(r)),('varP',v),('half',r-.5*d)]:
  s=inner(t)-inner(u)
  z=2*((t-u)*u[...,::-1]).mean(-1)
  for k in range(2,m-1):
   w=np.array([2,4*(k-2),(k-2)*(k-3)])/(k*(k-1))
   h=(s*w).sum(-1)-z
   g,tv,mc,up,leave=inference(h,m)
   if k in [2,m-2]:
    I=pairs(m,k);R=np.stack([np.setdiff1d(np.arange(m),a) for a in I])
    def direct(a):
     x=p[:,a];b=y[:,a]
     U=x.var(-1,ddof=1)+(x-b).mean(-1)**2-(x-b).var(-1,ddof=1)/a.shape[1]
     return U,{'zero':0.,'varP':x.var(-1,ddof=1),'half':U+.5*b.var(-1,ddof=1)}[name]
    H=direct(R)[0];U,B=direct(I)
    assert abs(((B-H)**2-(U-H)**2).mean()-g)<1.e-12
   rows.append([k,name,g,np.sqrt(tv) if tv>0 else np.nan,np.sqrt(mc),np.sqrt(up)])
 return rows
def main():
 out=[]
 for e in studies:
  b=np.load('blocks'+e+'.npz')
  for ep in ['edgeR','voom']:out.extend([[e,ep]+r for r in evaluate_one(b['P'],b[ep])])
 pd.DataFrame(out,columns='study endpoint k comparator signedAdvantage SE MCse blockSE'.split()).to_csv('boundary48.csv',index=False)
if __name__=='__main__':main()
