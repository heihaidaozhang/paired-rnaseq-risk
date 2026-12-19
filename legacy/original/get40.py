import sys,time,gzip,re,urllib.request as u,concurrent.futures as fut
from pathlib import Path
from hashlib import sha256
def uri(k):
 tag=k[0];e=k[1:];pre=f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE{e[:-3]}nnn/GSE{e}'
 return dict(I=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE{e}&targ=gsm&form=text&view=full',
 S=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE{e}&targ=self&form=text&view=full',
 C=f'https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE{e}&format=file&file=GSE{e}_raw_counts_GRCh38.p13_NCBI.tsv.gz&type=rnaseq_counts',
 M=pre+f'/matrix/GSE{e}_series_matrix.txt.gz')[tag]
def get(k):
 p=Path('geo/'+k+('.txt' if k[0] in 'IS' else '.gz'))
 for j in range(2):
  try:
   if not p.exists():
    with u.urlopen(uri(k),timeout=55) as f:x=f.read()
    if p.suffix=='.gz':assert gzip.decompress(x)[:1]
    else:assert b'^' in x[:100]
    p.write_bytes(x)
   x=p.read_bytes()
   if k[0]=='S':
    s=x.decode('utf8','replace')
    print(k,s.count('!Series_sample_id ='),re.findall('!Series_platform_id = (.*)',s),re.findall('!Series_title = (.*)',s)[0][:77],re.findall('!Series_overall_design = (.*)',s)[0][:95],flush=True)
   else:print(k,len(x),sha256(x).hexdigest(),flush=True)
   return
  except Exception as exc:
   if j:print(k,'failed',repr(exc),flush=True)
   time.sleep(1)
if __name__=='__main__':
 Path('geo').mkdir(exist_ok=True)
 with fut.ThreadPoolExecutor(3) as w:list(w.map(get,sys.argv[1:]))
