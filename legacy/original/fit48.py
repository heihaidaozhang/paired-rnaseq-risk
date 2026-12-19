import os,sys,subprocess,hashlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def freeze():
 paths='plan48.md design48.py meta.py markers43.py random43.txt riskdesign47.py count48.R fit48.py gather48.py risks47.py sensitivity47.py revisions.txt'.split()
 for e in ('154200','190923','201284'):
  paths+=['geo/I'+e+'.txt','geo/S'+e+'.txt','pairs'+e+'.csv','exclude'+e+'.txt']
  paths+=sorted(p.as_posix() for p in Path('geo').glob('GSE'+e+'*gz'))
 paths+=sorted(p.as_posix() for p in Path('ext').glob('*'))
 assert not Path('plan.lock').exists()
 Path('plan.lock').write_text(''.join(sha(p)+'  '+p+'\n' for p in paths))
def check():
 for l in Path('plan.lock').read_text().splitlines():
  h,p=l.split('  ');assert sha(p)==h,p
 print('protocol',sha('plan.lock'),flush=True)
def fit(k):
 env=dict(os.environ,LC_ALL='en_US.UTF-8',LANG='en_US.UTF-8',WORKERS=str(w),WORKER=str(k),OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
 with open(f'worker{k}.log','w') as f:
  for stage in ['inputs','panels']:
   subprocess.check_call(['Rscript','count48.R',stage,'1','154200','190923','201284'],stdout=f,stderr=subprocess.STDOUT,env=env)
if __name__=='__main__':
 if sys.argv[1]=='lock':freeze();check()
 else:
  check();w=int(sys.argv[1])
  with ThreadPoolExecutor(w) as pool:list(pool.map(fit,range(w)))
  check()
