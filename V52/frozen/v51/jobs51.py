from pathlib import Path as P
import sys,os,shutil,subprocess,hashlib,numpy as np
from concurrent.futures import ThreadPoolExecutor
old=P(os.environ.get('BASE49','../Panel投稿复核V49/reproduction'))
prev=P(os.environ.get('BASE50','../Panel审稿修订V50'))
def digest(p):return hashlib.sha256(P(p).read_bytes()).hexdigest()
def copy(e):
    src=prev if e in ['181143','292059'] else old
    for suf in ['cfg','bin']:shutil.copy2(src/f'ext/{e}.{suf}','ext')
    shutil.copy2(src/f'exclude{e}.txt','.')
def write(stage,e,L):
    f=P(f'ext/{stage}{e}.txt')
    f.write_text(''.join(k+' '+' '.join(map(str,np.sort(x)+1))+'\n' for k,x in L))
def design(e):
    copy(e)
    n=int(P(f'ext/{e}.cfg').read_text().split()[2])
    rng=np.random.default_rng([51,int(e),12])
    L=[];A=[]
    for j in range(50):
        a=rng.permutation(n)[:60].reshape(5,12);A.append(a)
        L.append((f'{j}D',a[0]))
        for k,b in enumerate(a[1:]):L.extend([(f'{j}P{k}',np.r_[a[0],b[:6]]),(f'{j}Y{k}',b)])
    write('fresh',e,L)
    np.save('ext/fresh'+e+'.npy',A)
    if e=='154200':
        z=np.load(old/f'layout{e}.npz')
        D=z['D'];a=z['A'][0,:4].ravel()
        rng=np.random.default_rng([51,int(e),99])
        L=[('0D',D)]
        A=[a]+[rng.choice(a,len(a),replace=True) for _ in range(99)]
        for j,x in enumerate(A):
            for k,b in enumerate(x.reshape(4,12)):
                L.extend([(f'{j}P{k}',np.r_[D,b[:6]]),(f'{j}Y{k}',b)])
        write('boot',e,L)
        np.save('ext/boot'+e+'.npy',A)
def run(stage,es,w,mode):
    def task(i):
        with open(f'logs/{stage}{mode}{i}.log','w') as f:
            subprocess.run(['Rscript','refit51.R',stage,str(i),str(w),mode,*es],check=True,stdout=f,stderr=subprocess.STDOUT)
    with ThreadPoolExecutor(w) as t:list(t.map(task,range(w)))
    print('PASS',stage,mode,flush=True)
def init():
    for d in ['cache','ext','logs','fit','results']:P(d).mkdir(exist_ok=True)
    for e in ['154200','201284']:design(e)
    paths=['refit51.R','jobs51.py','original51.md']+[p.as_posix() for p in sorted(P('ext').glob('*')) if p.name.startswith(('fresh','boot','154200','201284'))]
    P('study51.lock').write_text(''.join(digest(p)+'  '+p+'\n' for p in paths))
if __name__=='__main__':
    if sys.argv[1]=='init':init()
    elif sys.argv[1]=='full':
        w=int(sys.argv[2]);run('fresh',['154200','201284'],w,'both');run('boot',['154200'],w,'q')
    else:run(sys.argv[1],sys.argv[4:],int(sys.argv[2]),sys.argv[3])

