"""Independent index reconstruction for the R family check. Generated rows stay local."""
import os,sys,subprocess
from pathlib import Path
from collections import Counter
import numpy as np
base=Path(sys.argv[1]).resolve()
os.chdir(Path(__file__).resolve().parent)
E=['330551','193309','151243','155176','311770']
f=np.load(base/'base52/payload/frozen_source.npz')
source={str(g):int(s) for g,s,v in zip(f['symbol'],f['sg'],f['unique']) if v}
idx={}
for e in E:
    symbols=np.load(base/f'geo54/inputs/{e}.npy').tolist()
    unique=Counter(symbols)
    mask=np.zeros(len(symbols),dtype=int)
    for j in range(1,25):
        mask+=np.isfinite(np.fromfile(f'private/{e}_{j}.bin',dtype='<f8',count=len(symbols)))
    idx[e]={g:i+1 for i,g in enumerate(symbols) if g and unique[g]==1 and mask[i]==24}
u=sorted(set.intersection(*(set(v) for v in idx.values())))
for e in E:
    np.savetxt(f'private/map{e}.txt',[(idx[e][g],source.get(g,0)) for g in u],fmt='%d')
subprocess.run(['Rscript','--vanilla','common.R',str(base)],check=True,env=dict(os.environ,LANG='en_US.UTF-8',LC_ALL='en_US.UTF-8',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1'))
