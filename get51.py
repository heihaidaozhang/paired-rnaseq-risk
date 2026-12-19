from get40 import get
from pathlib import Path as P
import urllib.request as u,re,gzip,sys,concurrent.futures,shutil,time
def download(e):
    if not P(f'geo/S{e}.txt').exists():get('S'+e)
    if not P(f'geo/I{e}.txt').exists():get('I'+e)
    s=P(f'geo/S{e}.txt').read_text(encoding='utf8')
    urls=re.findall('!Series_supplementary_file = (.+)',s)
    for url in urls:
        if not re.search(r'count|Raw_gene',url,re.I) or 'serial_samples' in url:continue
        url=url.replace('ftp://','https://')
        p=P('geo')/url.split('/')[-1]
        if not p.exists():
            for j in range(3):
                try:
                    with u.urlopen(url,timeout=120) as req,open(str(p)+'.tmp','wb') as f:shutil.copyfileobj(req,f)
                    P(str(p)+'.tmp').replace(p);break
                except Exception as exc:print(e,exc);time.sleep(2)
        with gzip.open(p) as f:print(e,p,p.stat().st_size,f.readline()[:95],f.readline()[:80])
if __name__=='__main__':
    with concurrent.futures.ThreadPoolExecutor(2) as w:list(w.map(download,sys.argv[1:]))

