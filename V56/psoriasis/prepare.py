"""Deterministically import GSE66511 from GEO. No model fitting or contrasts."""
from pathlib import Path
import re, gzip, csv, hashlib, time, urllib.request
import numpy as np
HERE = Path(__file__).resolve().parent
CACHE = HERE / 'cache'
OUT = HERE / 'inputs'
META = ('I66511.txt', 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE66511&targ=gsm&form=text&view=full', '73722c02a515712976a6a8e0e18fe69303bc0f452019d6f3dc263c770a9c7a2f')
TABLE = ('GSE66511_Psoriasis_counts.txt.gz', 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE66nnn/GSE66511/suppl/GSE66511_Psoriasis_counts.txt.gz', '6c9428a9936e8903a1b8f4ba58504c4e4e5de2035050aaf02c10734e7fba09a0')

def sha(data):
    return hashlib.sha256(data).hexdigest()

def acquire(name, url, digest):
    CACHE.mkdir(exist_ok=True)
    dst = CACHE / name
    if not dst.exists():
        for i in range(5):
            try:
                with urllib.request.urlopen(url, timeout=80) as s:
                    data = s.read()
                if sha(data) != digest:
                    raise ValueError(f'Unexpected version of {name}. Check GEO source or supply the pinned snapshot.')
                dst.write_bytes(data)
                break
            except OSError:
                if i==4: raise
                time.sleep(2**i)
    if sha(dst.read_bytes()) != digest:
        raise ValueError(f'Invalid local snapshot {name}')
    return dst

def order66511():
    samples = acquire(*META).read_text(encoding='utf8').split('^SAMPLE = ')[1:]
    title = {}
    for s in samples:
        char = dict(re.findall(r'^!Sample_characteristics_ch1 = ([^:]+): (.*)',s,re.M))
        pair = int(char['subject']), char['disease']
        assert pair not in title and '!Sample_library_strategy = RNA-Seq' in s
        title[pair] = re.search(r'^!Sample_title = (.*)',s,re.M)[1]
    order = [(i,arm) for arm in ('LP','NLP') for i in range(1,13)]
    assert set(title)==set(order)|{(i,'C') for i in range(13,25)}
    assert len(set(title.values()))==36
    for i in range(1,13):
        assert title[i,'LP'].replace('H','T')==title[i,'NLP']
    return [title[t] for t in order], set(title.values())

def prepare():
    if not __debug__: raise RuntimeError('Run without -O')
    ids, expected = order66511()
    with gzip.open(acquire(*TABLE),'rt',encoding='utf-8',newline='') as f:
        records=csv.reader(f,delimiter='\t',quoting=csv.QUOTE_NONE)
        header=next(records)
        assert len(header)==37 and header[0]=='Symbol' and set(header[1:])==expected
        cols=[header.index(key) for key in ids]
        names=[]; rows=[]
        for row in records:
            assert len(row)==len(header)
            names.append(row[0])
            rows.append([int(row[i]) for i in cols])
    matrix=np.asarray(rows,dtype=np.int64).T
    d=len(names)
    assert matrix.shape==(24,d) and d==24364
    assert np.all((matrix>=0)&(matrix<2**31)) and np.all(matrix.sum(1)>0)
    z=np.ascontiguousarray(matrix,dtype='<i4')
    assert len({sha(row.tobytes()) for row in z})==24
    OUT.mkdir(exist_ok=True)
    z.tofile(OUT/'66511.bin')
    np.save(OUT/'66511.npy',np.asarray(names,dtype='U'))
    (OUT/'66511.cfg').write_bytes(f'66511 1 12 {d} {d} 1\n'.encode())
    got={f.name:sha(f.read_bytes()) for f in sorted(OUT.glob('66511.*'))}
    pin=HERE/'inputs.sha256'
    if pin.exists():
        assert got=={name:digest for digest,name in (line.split() for line in pin.read_text().splitlines())}
    for name,digest in got.items(): print(digest,name)
if __name__=='__main__':
    prepare()
