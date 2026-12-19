"""Retrieve the two study inputs with a digest check before parsing."""
from pathlib import Path
from get40 import uri
import urllib.request as u,hashlib,time
def download(e):
    assert e in ['150961','93326']
    rows=[l.split('  ',1) for l in Path('new51.lock').read_text().splitlines()]
    rows=[(h,Path(p)) for h,p in rows if p.startswith('geo/') and e in p]
    assert len(rows)==3
    Path('geo').mkdir(exist_ok=True)
    for h,p in rows:
        if p.exists() and hashlib.sha256(p.read_bytes()).hexdigest()==h:continue
        url=uri(p.stem) if p.suffix=='.txt' else f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE{e[:-3]}nnn/GSE{e}/suppl/{p.name}'
        for j in range(4):
            try:
                req=u.Request(url,headers={'Cache-Control':'no-cache','User-Agent':'paired-rnaseq-risk/51'})
                with u.urlopen(req,timeout=120) as f:data=f.read()
                if hashlib.sha256(data).hexdigest()!=h:raise ValueError(f'unexpected digest for {len(data)} bytes')
                tmp=p.with_suffix(p.suffix+'.verified')
                tmp.write_bytes(data)
                if p.exists():
                    stale=p.with_suffix(p.suffix+'.previous')
                    if stale.exists():raise FileExistsError(stale)
                    p.rename(stale)
                tmp.replace(p)
                break
            except (OSError,ValueError) as err:
                print('Download check',p,j+1,err,flush=True)
                if j==3:raise
                time.sleep(2*(j+1))
        assert hashlib.sha256(p.read_bytes()).hexdigest()==h
