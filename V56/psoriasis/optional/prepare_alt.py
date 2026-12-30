"""Optional same-libraries processing sensitivity. No primary file is modified."""
from pathlib import Path
import csv, gzip, sys
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from prepare import acquire,sha
from prepare67785 import order67785
from prepare63980 import ANNOT
OUT=HERE.parent/'alt'
TABLE=('GSE67785_raw_counts_GRCh38.p13_NCBI.tsv.gz',
       'https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE67785&format=file&file=GSE67785_raw_counts_GRCh38.p13_NCBI.tsv.gz',
       'dac6e5b6126eaeff9b76f5a12f4a8567582da9bc74c7737d46766a64ed25a538')

def prepare():
    if not __debug__:raise RuntimeError('Run without -O')
    ids=[f.split('_')[0] for f in order67785()]
    with gzip.open(acquire(*ANNOT),'rt',encoding='utf8') as h:
        assert h.readline().startswith('GeneID\tSymbol\t')
        mapping=dict(row.split('\t',2)[:2] for row in h)
    with gzip.open(acquire(*TABLE),'rt',encoding='utf8',newline='') as h:
        reader=csv.reader(h,delimiter='\t',quoting=csv.QUOTE_NONE)
        head=next(reader)
        assert head[0]=='GeneID' and len(head)==29 and set(head[1:])==set(ids)
        cols=[head.index(id_) for id_ in ids]
        rows={}
        for rec in reader:
            assert len(rec)==len(head) and rec[0] not in rows
            rows[rec[0]]=[int(rec[i]) for i in cols]
    assert len(mapping)==39376 and set(rows)==set(mapping)
    names=[mapping[k] for k in rows]
    matrix=np.asarray(list(rows.values()),dtype=np.int64).T
    d=len(names)
    assert matrix.shape==(28,d) and np.all((matrix>=0)&(matrix<2**31)) and np.all(matrix.sum(1)>0)
    z=np.ascontiguousarray(matrix,dtype='<i4')
    assert len({sha(row.tobytes()) for row in z})==28
    OUT.mkdir(exist_ok=True)
    z.tofile(OUT/'67785.bin')
    np.save(OUT/'67785.npy',np.asarray(names,dtype='U'))
    (OUT/'67785.cfg').write_bytes(f'67785 1 14 {d} {d} 1\n'.encode())
    got={f.name:sha(f.read_bytes()) for f in sorted(OUT.glob('67785.*'))}
    pin=HERE/'alt.sha256'
    if pin.exists():
        assert got=={name:digest for digest,name in (line.split() for line in pin.read_text().splitlines())}
    for name,digest in got.items(): print(digest,name)
if __name__=='__main__':
    prepare()
