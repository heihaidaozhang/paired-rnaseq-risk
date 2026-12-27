"""Post hoc exhaustive/sampled assignment audit. Same unmodified refit51.R and assay.
Batches have disjoint names. A verified cache retains event labels and full-fit hashes.
No person labels or expression matrices are written to replay/.
"""
from pathlib import Path as P
from itertools import combinations
from concurrent.futures import ThreadPoolExecutor
import os,sys,numpy as np,hashlib,subprocess,shutil,argparse
from seal import stamp,seal,digest,check
from collections import Counter
Q=P('work/panels');C=Q/'cache';K=192
series=['283313','244679']
def schedule(e):
 if e=='283313':
    a=np.array(list(combinations(range(18),12)),dtype='int16')
    assert a.shape==(18564,12)
 else:
    g=np.random.default_rng([52,244679,512])
    a=np.sort(np.stack([g.permutation(24) for j in range(512)]).reshape(-1,12),axis=1).astype('int16')
    assert a.shape==(1024,12) and np.all(np.sort(a.reshape(-1,24),axis=1)==np.arange(24))
 return a
def roster():
 out=[]
 for e in series:
    a=schedule(e)
    for lo in range(0,len(a),K):
        tag=f'block{len(out):03}'
        jobs={f'Y{i:05}':row for i,row in enumerate(a[lo:lo+K],lo)}
        line=''.join(t+' '+' '.join(map(str,r+1))+'\n' for t,r in jobs.items())
        out.append((tag,e,lo,len(jobs),line))
 assert len(out)==103
 return out
def index():
 return 'batch,study,startIndex,panels,scheduleSHA256\n'+''.join(','.join(map(str,[tag,e,lo,n,hashlib.sha256(data.encode('ascii')).hexdigest()]))+'\n' for tag,e,lo,n,data in roster())
def lock():
 a=P('plan/PanelAudit.utc');b=P('plan/PanelSchedule.csv')
 assert not (a.exists() or b.exists() or C.exists() or P('plan/PanelAudit.sha256').exists())
 b.write_bytes(index().encode());a.write_text(stamp())
 paths=[a,b,P('plan/PanelAudit.md'),P('plan/PilotCheck.sha256'),P('plan/Analysis.sha256'),
    P('refit51.R'),P('scripts/panel_engine.py')]
 for e in series:
    paths.extend(P(x) for x in ['exclude'+e+'.txt','work/map'+e+'.npz','work/design'+e+'.npz','ext/'+e+'.cfg'])
 seal(paths,'plan/PanelAudit.sha256')
 print(a.read_text(),digest(P('plan/PanelAudit.sha256')))
def init():
 check('plan/PanelAudit.sha256')
 assert P('plan/PanelSchedule.csv').read_bytes()==index().encode()
 for d in ('ext','fit','logs','cache'):(Q/d).mkdir(parents=True,exist_ok=True)
 for e in series:
    for f in [P('ext/'+e+'.bin'),P('ext/'+e+'.cfg'),P('exclude'+e+'.txt')]:
        x=Q/f
        if not x.exists():shutil.copyfile(f,x)
        assert digest(x)==digest(f)
    z=P('plan/Analysis.sha256').read_text(encoding='utf8').splitlines()
    assert digest(P('ext/'+e+'.bin'))+'  ext/'+e+'.bin' in z
 for name,e,lo,n,data in roster():
    f=Q/'ext'/(name+e+'.txt')
    if not f.exists():f.write_bytes(data.encode('ascii'))
    assert f.read_bytes()==data.encode('ascii')
def features(e):
 q=np.load('source/frozen_predictions.npz')
 pos=np.load('work/map'+e+'.npz')
 return pos['ti'],q['sg'][pos['si']]
def validate(batch):
 name,e,lo,n,_=batch
 p=C/(name+'.npz')
 with np.load(p) as r:
    mat=r['event'];sig=r['sha']
    assert r['study']==e and r['lo']==lo and n==len(mat)==len(sig)
    assert mat.shape==(n,(len(features(e)[0])+7)//8) and mat.dtype==np.uint8
    assert sig.shape==(n,32) and sig.dtype==np.uint8
    assert r['fingerprint']==hashlib.sha256(mat.tobytes()+sig.tobytes()).hexdigest()
 return mat,sig
def one_batch(batch,w):
 name,e,lo,n,line=batch
 out=C/(name+'.npz')
 cfg=(Q/'ext'/(e+'.cfg')).read_text().split()
 d=int(cfg[3])
 tags=[r.split()[0] for r in line.splitlines()]
 assert len(tags)==n and (Q/'ext'/(name+e+'.txt')).read_bytes()==line.encode('ascii')
 files=[Q/'fit'/(name+e+'_'+t+'_q.bin') for t in tags]
 if not out.exists():
    print(stamp(),'starting',name,e,lo,n,'workers',w,flush=True)
    def worker(i):
        env=dict(os.environ)
        for key in ('R_LIBS','R_LIBS_USER'):env[key]=P('lib').resolve().as_posix()
        env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',LANG='en_US.UTF-8',LC_ALL='en_US.UTF-8')
        with (Q/'logs'/f'{name}_{i}.txt').open('a',encoding='utf8') as f:
            cmd=['Rscript','../../refit51.R',name,str(i),str(w),'q',e]
            return subprocess.run(cmd,cwd=Q,env=env,stdout=f,stderr=subprocess.STDOUT).returncode
    with ThreadPoolExecutor(w) as workers:
        res=list(workers.map(worker,range(w)))
    if any(res):raise RuntimeError('R worker failed, see '+str(Q/'logs'/name)+'*.txt')
    idx,sg=features(e)
    Y=[];digestList=[]
    for t,p in zip(tags,files):
        rec=p.with_suffix('.ok').read_text().split()
        assert rec[:3]==[e,t,'12']
        b=p.read_bytes()
        assert len(b)==24*d,(p,len(b),d)
        x=np.frombuffer(b,dtype='<f8').reshape(3,d)
        assert np.isfinite(x).all() and 0<=x[0].min()<=x[0].max()<=1
        assert int((x[0]<=.05).sum())==int(rec[4])
        Y.append(np.packbits((x[0,idx]<=.05)&(x[1,idx]*sg>0)))
        digestList.append(np.frombuffer(hashlib.sha256(b).digest(),dtype=np.uint8))
    mat=np.stack(Y);sig=np.stack(digestList)
    temp=out.with_suffix('.pending')
    with temp.open('wb') as f:np.savez_compressed(f,study=e,lo=lo,event=mat,sha=sig,fingerprint=hashlib.sha256(mat.tobytes()+sig.tobytes()).hexdigest())
    temp.replace(out)
 a,sig=validate(batch)
 # Remove only this stage's own redundant count-test intermediates after verifying the saved labels and digests.
 base=(Q/'fit').resolve()
 assert base.is_relative_to(P.cwd().resolve()) and base.name=='fit'
 for p,s in zip(files,sig):
    assert p.resolve().parent==base and p.name.startswith(name+e+'_Y') and p.name.endswith('_q.bin')
    ok=p.with_suffix('.ok')
    if p.exists():
        assert hashlib.sha256(p.read_bytes()).digest()==s.tobytes()
        p.unlink()
    if ok.exists():ok.unlink()
 print(stamp(),'verified',name,e,lo,n,flush=True)
def export():
 init()
 for e in series:
    rows=[validate(v) for v in roster() if v[1]==e]
    A,B=[np.concatenate(x) for x in zip(*rows)]
    assert len(A)==len(schedule(e))
    P('replay').mkdir(exist_ok=True)
    np.savez_compressed('replay/pools'+e+'.npz',event=A,sha=B)
    print(e,len(A),hashlib.sha256(A.tobytes()+B.tobytes()).hexdigest())
def run(w,start,stop):
 init()
 for d in roster()[start:stop]:one_batch(d,w)
 check('plan/PanelAudit.sha256')
if __name__=='__main__':
 cli=argparse.ArgumentParser()
 cli.add_argument('stage',choices=['lock','setup','run','export'])
 cli.add_argument('--workers',type=int,default=2)
 cli.add_argument('--start',type=int,default=0);cli.add_argument('--stop',type=int,default=103)
 z=cli.parse_args()
 assert __debug__ and 1<=z.workers<=9 and 0<=z.start<z.stop<=103
 if z.stage=='lock':lock()
 elif z.stage=='setup':init()
 elif z.stage=='export':export()
 else:run(z.workers,z.start,z.stop)
