from pathlib import Path as P
import os,sys,hashlib,zipfile,urllib.request,shutil,csv,re
from contextlib import contextmanager
B=P('base52').absolute()
L=['244679','283313','306437','137430','141571']
def sha(p):return hashlib.sha256(P(p).read_bytes()).hexdigest()
def get(p,url,h,local=None):
    if not p.exists():
        p.parent.mkdir(exist_ok=True,parents=True)
        if local and P(local).exists():shutil.copyfile(local,p)
        else:
            for attempt in range(3):
                try:
                    data=urllib.request.urlopen(url,timeout=220).read()
                    assert hashlib.sha256(data).hexdigest()==h,url
                    p.write_bytes(data);break
                except Exception:
                    if attempt==2:raise
    assert sha(p)==h,str(p)
@contextmanager
def chdir(d):
    cwd=P.cwd()
    try:
        os.chdir(d);yield
    finally:os.chdir(cwd)
def setup():
    local=os.getenv('PREVIOUS')
    z=P('Paired_RNAseq_V52.zip')
    get(z,'https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v52.0.0/V52-downloads/'+z.name,'6738a03900d9010074dec8dd18bf850bc9027c3af93c6634bf9de020dc43ce0c',os.getenv('ARCHIVE'))
    with zipfile.ZipFile(z) as f:f.extractall(B)
    for l in (B/'SHA256SUMS.txt').read_text().splitlines():
        h,k=l.split('  ',1);assert sha(B/k)==h,k
    for r in csv.DictReader((B/'payload/sources.csv').open()):
        k=r['file']
        if any(e in k for e in L) and k.startswith(('raw/','metadata/')):
            get(B/k,r['url'],r['sha256'],P(local)/k if local else None)
    with chdir(B):
        sys.path.insert(0,str(B/'scripts'))
        from raw52 import rebuild
        for e in L:rebuild(e)
        for l in P('payload/matrices.sha256').read_text().splitlines():
            h,k=l.split('  ',1)
            if any(e in k for e in L):assert sha(k)==h
    print('Base study matrices verified')
if __name__=='__main__':setup()