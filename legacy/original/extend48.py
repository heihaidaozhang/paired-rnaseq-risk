from design48 import *
import design48
from markers43 import symbols
from fit48 import sha,check
import os,subprocess,concurrent.futures
e='96783'
studies[e]=(207,8)
def extra(key):
 if key!=e:return matrix(key)
 a=meta(e)
 assert a.title.is_unique and a.gsm.is_unique and (a.title==a.library_id).all()
 assert a.groupby('src').phase.nunique().max()==1
 c=pd.read_csv(next(Path('geo').glob('GSE96783*counts*.gz')),sep='\t',index_col=0)
 assert set(c)==set(a.title) and c.columns.is_unique and c.index.is_unique
 u=a[a.stim=='CR'].set_index('src');v=a[a.stim=='NS'].set_index('src')
 assert u.index.is_unique and v.index.is_unique
 ids=sorted(set(u.index)&set(v.index));assert len(ids)==207
 x,y=u.loc[ids],v.loc[ids]
 Y=c[list(x.title)+list(y.title)].values
 assert np.min(Y)>=0 and Y.sum(0).min()>0 and np.all(Y==np.rint(Y))
 _,sel=markerindex(symbols(c.index,'ens'))
 print(c.shape,Y.shape,len(sel))
 return Y,pd.DataFrame(dict(case=x.gsm,control=y.gsm,stratum=x.phase)),sel
design48.matrix=extra
def lock():
 files=['plan.lock','extension48.md','extend48.py','pairs96783.csv','exclude96783.txt','geo/gene.gz','geo/I96783.txt','geo/S96783.txt']
 files+=sorted(p.as_posix() for p in Path('geo').glob('GSE96783*gz'))
 files+=sorted(p.as_posix() for p in Path('ext').glob('96783.*'))
 assert not Path('extension.lock').exists()
 Path('extension.lock').write_text(''.join(sha(f)+'  '+f+'\n' for f in files))
def verify():
 check()
 for l in Path('extension.lock').read_text().splitlines():
  h,p=l.split('  ');assert sha(p)==h,p
 print('supplement',sha('extension.lock'),flush=True)
def job(i):
 env=dict(os.environ,LC_ALL='en_US.UTF-8',LANG='en_US.UTF-8',WORKERS=str(w),WORKER=str(i),OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
 with open(f'extra{i}.log','w') as f:
  for stage in ['inputs','panels']:
   subprocess.check_call(['Rscript','count48.R',stage,'1',e],stdout=f,stderr=subprocess.STDOUT,env=env)
if __name__=='__main__':
 if sys.argv[1]=='prep':prepare(e)
 elif sys.argv[1]=='lock':lock();verify()
 else:
  verify();w=int(sys.argv[1])
  with concurrent.futures.ThreadPoolExecutor(w) as pool:list(pool.map(job,range(w)))
  verify()
  import gather48
  gather48.collect(e)
