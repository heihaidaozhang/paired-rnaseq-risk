"""Redraw discovery using eight stored validation blocks. Launch from the supplement root."""
from pathlib import Path
import numpy as np,sys,os,subprocess,shutil,hashlib
from concurrent.futures import ThreadPoolExecutor
root=Path(os.environ.get('BASE49','../Panel投稿复核V49/reproduction'))
series=['154200','190923','201284','96783']
def filehash(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def fit(e,j,base=Path('.')):
    f=base/'fit'/f'{e}_{j}q.bin'
    assert f.with_suffix('.ok').exists(),f
    return np.fromfile(f).reshape(6,-1)
def ids(e,a,alpha):
    b=(a[0]<=alpha)&(a[1]!=0)
    b[np.loadtxt(f'exclude{e}.txt',int)-1]=False
    return np.flatnonzero(b)
def sets(e,arr,n,d,cut=None):
    x=Path('ext')
    (x/f'{e}.cfg').write_text(f'{e} {cut or len(arr)} {n} {d} {d} {len(arr)}\n')
    (x/f'{e}.sets').write_text(''.join(' '.join(map(str,sorted(v+1)))+'\n' for v in arr))
def runr(keys,stage,w,tag):
    def launch(i):
        env=dict(os.environ,LC_ALL='en_US.UTF-8',LANG='en_US.UTF-8',WORKERS=str(w),WORKER=str(i),OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
        with open(f'{tag}{i}.log','w') as f:subprocess.run(['Rscript','count48.R',stage,'1',*keys],env=env,stdout=f,stderr=subprocess.STDOUT,check=True)
    with ThreadPoolExecutor(w) as pool:list(pool.map(launch,range(w)))
def setup(e):
    z=np.load(root/f'layout{e}.npz')
    _,_,n,d,_,_=(root/'ext'/f'{e}.cfg').read_text().split()
    n=int(n)
    for suf in ['bin','ix']:shutil.copy2(root/'ext'/f'{e}.{suf}',f'ext/{e}.{suf}')
    shutil.copy2(root/f'exclude{e}.txt','.')
    A=z['A'];J,m,_=A.shape
    rng=np.random.default_rng([50,int(e),1])
    D=[];panels=[];source=[]
    for _ in range(30):
        j=rng.integers(J)
        I=rng.permutation(m)[:8]
        x=A[j,I]
        pool=np.setdiff1d(np.arange(n),x.ravel())
        disc=rng.permutation(pool)[:12]
        assert len(set(np.r_[disc,x.ravel()]))==108
        D.append(disc);panels.append(x);source.append(2+J*m+j*m+I)
    assert len(set(tuple(sorted(s)) for s in D))==30
    np.savez('redraw'+e+'.npz',D=D,A=panels,source=source)
    sets(e,D,n,d)
def setup_pilot(e):
    z=np.load('redraw'+e+'.npz')
    _,_,n,d,_,_=Path(f'ext/{e}.cfg').read_text().split()
    data=list(z['D']);ix=np.full((30,8),-1)
    for j,(D,A) in enumerate(zip(z['D'],z['A'])):
        if len(ids(e,fit(e,j+1),.10)):
            for k,b in enumerate(A):
                data.append(np.r_[D,b[:6]]);ix[j,k]=len(data)
    sets(e,data,n,d)
    np.save('pilot'+e+'.npy',ix)
    print(e,len(data),flush=True)
if __name__=='__main__':
    w=int(sys.argv[1])
    Path('ext').mkdir(exist_ok=True)
    assert not Path('outer.lock').exists()
    for e in series:setup(e)
    paths=['outer.py','count48.R','protocol.md']+['redraw'+e+'.npz' for e in series]+[f'ext/{e}.bin' for e in series]
    Path('outer.lock').write_text(''.join(filehash(p)+'  '+p+'\n' for p in paths))
    runr(series,'inputs',w,'discover')
    for e in series:setup_pilot(e)
    runr(series,'inputs',w,'pilot')
    print('Completed redraws')

