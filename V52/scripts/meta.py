import sys,time,re,concurrent.futures as cf,urllib.request as u,hashlib
from pathlib import Path as P
from threading import Lock
clock=0;lock=Lock()
def uri(k):
 e=k[1:];return f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE{e}&targ="+dict(S='self',I='gsm')[k[0]]+"&form=text&view=full"
def fetch(k):
 global clock
 p=P('metadata/'+k+'.txt')
 if p.exists():return
 for j in range(4):
    try:
        with lock:
            time.sleep(max(clock-time.monotonic(),0))
            clock=time.monotonic()+.66
        with u.urlopen(u.Request(uri(k),headers={'User-Agent':'paired-rnaseq-risk/52'}),timeout=120) as f:data=f.read()
        assert data[:50].strip().startswith(b'^SERIES' if k[0]=='S' else b'^SAMPLE'),data[:60]
        if k[0]=='I':
            s=P('metadata/S'+k[1:]+'.txt')
            if s.exists():assert s.read_bytes().count(b'!Series_sample_id =')==data.count(b'^SAMPLE =')
        p.write_bytes(data);print(k,len(data),hashlib.sha256(data).hexdigest());return
    except Exception as ex:print(k,repr(ex)[:150]);time.sleep(j*3)
def show(e):
 p=P('metadata/S'+e+'.txt')
 if not p.exists():return
 s=p.read_text(encoding='utf8',errors='replace')
 r=lambda k:re.findall('!Series_'+k+' = (.*)',s)
 print(e,s.count('!Series_sample_id ='), (' '.join(r('overall_design')) or ' '.join(r('title')))[:365],','.join(t.split('/')[-1] for t in r('supplementary_file'))[:200])
if __name__=='__main__':
 if sys.argv[1]=='show':
    for e in sys.argv[2:] or [p.stem[1:] for p in P('metadata').glob('S*.txt')]:show(e)
 else:
    with cf.ThreadPoolExecutor(3) as t:list(t.map(fetch,[sys.argv[1]+e for e in sys.argv[2:]]))
