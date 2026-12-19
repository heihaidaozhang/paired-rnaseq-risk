from design48 import studies
import numpy as np
from pathlib import Path
from scipy.special import expit
def read(e,i):
 p=Path('fit/%s_%dq'%(e,i));assert p.with_suffix('.ok').exists(),p
 return np.fromfile(p.with_suffix('.bin')).reshape(6,-1).T
def collect(e):
 z=np.load('layout'+e+'.npz');A=z['A'];n=A.size//12
 a=read(e,1);sel=np.loadtxt('exclude'+e+'.txt',int)-1
 keep=a[:,1]!=0;keep[sel]=False;ix=np.where(keep&(a[:,0]<=.05))[0]
 count=len(ix)
 if not count:
  i=np.where(keep)[0];ix=i[np.lexsort((i,-abs(a[i,2]),a[i,0]))[:100]]
 assert len(ix)>0
 sg=np.sign(a[ix,1]);pred=[];lab=[]
 for j in range(n):
  x=read(e,2+j)[ix,2]*sg
  pred.append(expit(-2.9197880475487454+.7340060990725358*x.clip(-12,12)))
  y=read(e,2+j+n)[ix]
  lab.append([(y[:,k]<=.05)&(y[:,k+1]*sg>0) for k in (0,3)])
 lab=np.array(lab);pred=np.array(pred)
 P=pred.mean(1).reshape(A.shape[:2])
 E,V=lab.mean(2).T.reshape((2,)+P.shape)
 np.savez_compressed('blocks'+e+'.npz',P=P,edgeR=E,voom=V,discoveries=count,ix=ix,sg=sg)
 np.savez_compressed('gene'+e+'.npz',pred=pred,lab=np.packbits(lab,axis=2),discovery=a[ix,2]*sg)
 print(e,count,len(ix),P.mean(),E.mean(),V.mean())
if __name__=='__main__':
 for e in studies:collect(e)
