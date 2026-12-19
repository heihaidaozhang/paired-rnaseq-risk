from pathlib import Path
import re,urllib.request as u,concurrent.futures as f,gzip,sys,hashlib
def fetch(args):
 k,url=args
 p=Path('geo')/url.split('/')[-1]
 for t in range(3):
  try:
   if not p.exists():
    with u.urlopen(url,timeout=100) as r:b=r.read()
    gzip.decompress(b)
    p.write_bytes(b)
   with gzip.open(str(p),'rb') as h:print(k,p,hashlib.sha256(p.read_bytes()).hexdigest(),h.readline()[:135],h.readline()[:90],flush=True)
   break
  except Exception as e:print(k,e,flush=True)
files=[(k,s.replace('ftp:','https:')) for k in sys.argv[1:] for s in re.findall('!Series_supplementary_file = (.+)',Path('geo/S'+k+'.txt').read_text(encoding='utf8')) if 'count' in s.lower()]
with f.ThreadPoolExecutor(3) as w:list(w.map(fetch,files))
