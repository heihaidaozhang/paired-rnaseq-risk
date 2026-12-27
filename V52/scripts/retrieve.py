"""Transport only. No statistical analysis. Raw archive locations derive from GEO series records."""
from pathlib import Path as P
import sys,re,time,hashlib,gzip,urllib.request as u,concurrent.futures as cf
def ncbi(e):return f'https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE{e}&format=file&file=GSE{e}_raw_counts_GRCh38.p13_NCBI.tsv.gz&type=rnaseq_counts'
def supp(e):return [x.replace('ftp://','https://') for x in re.findall('!Series_supplementary_file = (.+)',P('metadata/S'+e+'.txt').read_text(encoding='utf8',errors='replace')) if 'ftp.ncbi.nlm.nih.gov/' in x]
def source(k):
 e=k.split(':')[0]
 if ':' in k:
    j=k.split(':')[1]
    if j=='N':return f'GSE{e}_raw_counts_GRCh38.p13_NCBI.tsv.gz',ncbi(e)
    url=supp(e)[int(j)]
 else:
    assert len(supp(e))==1,k
    url=supp(e)[0]
 return url.split('/')[-1],url
def fetch(k):
 fn,url=source(k);dest=P('raw')/fn;temp=dest.with_suffix(dest.suffix+'.partial')
 if dest.exists():return
 for i in range(4):
    try:
        with u.urlopen(u.Request(url,headers={'User-Agent':'paired-rnaseq-risk/52'}),timeout=180) as f:
            first=f.read(512)
            if fn.endswith('.gz'):assert first[:2]==b'\x1f\x8b',f'non-gzip response ({len(first)})'
            with temp.open('wb') as out:
                out.write(first)
                while z:=f.read(262144):out.write(z)
            if f.headers.get('Content-Length'):assert temp.stat().st_size==int(f.headers['Content-Length'])
        if fn.endswith('.gz'):
            with gzip.open(temp,'rb') as g:
                while g.read(1048576):pass
        temp.replace(dest)
        print(k,fn,dest.stat().st_size,hashlib.sha256(dest.read_bytes()).hexdigest(),flush=True);return
    except Exception as exc:
        print('retrieval',k,i,repr(exc)[:170],flush=True)
        if getattr(exc,'code',None)==404:break
        time.sleep(3*(i+1))
 print('FAILED',k)
if __name__=='__main__':
 with cf.ThreadPoolExecutor(3) as t:list(t.map(fetch,sys.argv[1:]))
