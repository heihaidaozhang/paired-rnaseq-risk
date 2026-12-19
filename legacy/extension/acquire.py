from pathlib import Path
import urllib.request as net,sys,re,gzip,hashlib,concurrent.futures as cf
def get(e):
 s=Path(f'geo/S{e}.txt').read_text(encoding='utf8')
 files=[f.replace('ftp://','https://') for f in re.findall('!Series_supplementary_file = (.*)',s) if f.endswith(('GSE181143_count_data.csv.gz','GSE292059_counts_raw.tsv.gz'))]
 for link in files:
    p=Path('geo')/link.split('/')[-1]
    for j in range(3):
        try:
            if not p.exists():
                b=net.urlopen(link,timeout=125).read()
                gzip.decompress(b)
                p.write_bytes(b)
            print(e,p,p.stat().st_size,hashlib.sha256(p.read_bytes()).hexdigest(),gzip.open(p).readline()[:100],flush=True);break
        except Exception as ex:print(e,ex)
if __name__=='__main__':
 with cf.ThreadPoolExecutor(2) as w:list(w.map(get,sys.argv[1:]))


