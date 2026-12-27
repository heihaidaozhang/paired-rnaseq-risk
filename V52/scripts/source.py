"""Reconstruct the already published-code V51 source predictors. Never reads external targets."""
from pathlib import Path as P
import sys,zipfile,shutil,hashlib,numpy as np,pandas as pd,gzip
from scipy.special import expit
from seal import seal,digest,check
from describe import read
sys.path.insert(0,str(P('frozen/v51').resolve()))
from markers43 import markerindex
from jobs51 import write
def prepare():
 z=zipfile.ZipFile('frozen/portal/Additional file 3.zip')
 for file in ['cache/'+p+'154200.npz' for p in ['blocks','gene','layout']]:z.extract(file,'source')
 z.extract('geo/gene.gz')
 for file in ['refit51.R','random43.txt']:shutil.copyfile('frozen/v51/'+file,file)
 for folder in ['ext','source','fit','logs','work','results','geo']:P(folder).mkdir(exist_ok=True)
 h={l.split('  ')[1]:l.split('  ')[0] for l in z.read('plan.lock').decode().splitlines() if '  ' in l}
 for file in ['geo/I154200.txt','geo/S154200.txt','geo/GSE154200_countMat.txt.gz']:
    if not P(file).exists():raise FileNotFoundError(file)
    assert digest(P(file))==h[file],file
 a=read(154200,'geo')
 t=pd.crosstab(a['patient id'],a.source)
 keys=sorted(t[(t['lesional skin']==1)&(t['non-lesional skin']==1)].index)
 case,control=[a[a.source==s].set_index('patient id').loc[keys] for s in ['lesional skin','non-lesional skin']]
 assert len(keys)==186 and case.diagnosis.equals(control.diagnosis)
 x=pd.read_csv('geo/GSE154200_countMat.txt.gz',sep='\t',index_col=0,keep_default_na=False)
 m=x[list(case.title)+list(control.title)].to_numpy()
 assert m.min()>=0 and (m<2**31).all()
 m.astype('<i4').T.tofile('ext/154200.bin')
 assert digest(P('ext/154200.bin'))==h['ext/154200.bin']
 P('ext/154200.cfg').write_text('154200 225 186 28515 28515 449\n')
 np.savetxt('exclude154200.txt',np.array(markerindex(x.index)[1])+1,fmt='%d')
 layout=np.load('source/cache/layout154200.npz')
 d=layout['D'];A=layout['A'][0];assert len(np.unique(np.r_[d,A.ravel()]))==180
 write('hist','154200',[('D',d)]+[(f'P{i}',np.r_[d,b[:6]]) for i,b in enumerate(A)]+[(f'Y{i}',b) for i,b in enumerate(A)])
 print('verified historical source count hash and design',case.iloc[d].diagnosis.value_counts().to_dict())
def freeze():
 def readfit(s):
    p=P('fit/hist154200_'+s+'_both.bin');assert p.with_suffix('.ok').exists()
    return np.fromfile(p).reshape(6,-1)
 D=readfit('D');ok=(D[0]<=.05)&(D[1]!=0);ok[np.loadtxt('exclude154200.txt',dtype=int)-1]=False
 ix=np.flatnonzero(ok);sg=np.sign(D[1,ix])
 b=np.load('source/cache/blocks154200.npz');g=np.load('source/cache/gene154200.npz')
 assert np.array_equal(b['ix'],ix) and len(ix)==5141
 z=np.array([readfit(f'P{i}')[2,ix]*sg for i in range(14)])
 prob=expit(-2.9197880475487454+.7340060990725358*z.clip(-12,12))
 v=np.array([readfit(f'Y{i}')[:,ix] for i in range(14)])
 y=((v[:,0,:]<=.05)&(v[:,1,:]*sg>0)).astype('uint8')
 assert np.array_equal(y,np.unpackbits(g['lab'][:14,0,:],axis=1,count=len(ix)))
 delta=np.max(abs(prob.mean(1)-b['P'][0]))
 assert delta<1e-11,delta
 symbols=pd.read_csv('geo/GSE154200_countMat.txt.gz',sep='\t',usecols=[0],keep_default_na=False).iloc[:,0].astype(str)
 unambiguous=(~symbols.duplicated(keep=False)&symbols.ne('')).iloc[ix].to_numpy()
 print('ambiguous in full source catalogue',sum(~unambiguous),'of',len(ix))
 np.savez_compressed('source/frozen_predictions.npz',unique=unambiguous,symbol=symbols.iloc[ix].to_numpy(dtype='U'),p=prob,sg=sg.astype('int8'),y=y,ix=ix)
 print('PASS source genes',len(ix),'pilots',len(prob),'max abs P deviation',delta,'identical labels',y.size)
if __name__=='__main__':
 if sys.argv[1]=='prep':prepare()
 elif sys.argv[1]=='freeze':freeze()
