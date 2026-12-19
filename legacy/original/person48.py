"""No patient duplicated between roles. Patient jackknife of the permutation-averaged functional."""
from statistics48 import *
def person(g,delta):
 # delta [...,J,n] for all subjects outside discovery. Unused subjects have zero contrast.
 J,n=delta.shape[-2:]
 assert np.max(abs(delta.mean(-1)))<1.e-10
 raw=(n-1)*np.mean(delta.mean(-2)**2,-1)
 noise=(n-1)*np.mean(delta.var(axis=-2,ddof=1),-1)/J
 mc=g.var(axis=-1,ddof=1)/J
 return raw,noise,np.maximum(0,raw-noise)+mc
def real():
 out=[]
 for e in studies:
  z=np.load('blocks'+e+'.npz');L=np.load('layout'+e+'.npz');S=L['A']
  J,m,r=S.shape;n=studies[e][0]-12
  for ep in ('edgeR','voom'):
   K=kernels(z['P'],z[ep],range(2,m-1))
   for key,h in K.items():
    t,v,mc,jack,leave=inference(h,m)
    g=h.mean(-1)
    diff=np.zeros((J,n+12))
    diff[np.arange(J)[:,None,None],S]=(leave-g[:,None])[:,:,None]
    diff=np.delete(diff,L['D'],axis=1)
    raw,noise,var=person(g,diff)
    lo,hi=(t-1.96*np.sqrt(var),t+1.96*np.sqrt(var)) if var>0 else (np.nan,np.nan)
    out.append([e,ep,key,t,n,raw,noise,raw-noise,var,np.sqrt(var),lo,hi,np.max(abs(diff.mean(0))),np.min(t+diff.mean(0)),np.max(t+diff.mean(0))])
 df=pd.DataFrame(out,columns='study endpoint method gain n naive noise corrected variance se low high maximumShift minDeleted maxDeleted'.split())
 df.to_csv('patients48.csv',index=False)
 print(df[(df.endpoint=='edgeR')&(df.method=='signed')].to_string(index=False))
if __name__=='__main__':real()
