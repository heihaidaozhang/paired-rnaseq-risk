"""Deterministically import GSE67785 and verify its explicit patient pair map."""
import re, csv, tarfile, io, gzip
import numpy as np
from prepare import HERE, OUT, acquire, sha

META=('I67785.txt','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67785&targ=gsm&form=text&view=full','af25761c2a5834663272b42e1e20fe65517e36756fc96bf337805da85dace1c0')
TABLE=('GSE67785_RAW.tar','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE67nnn/GSE67785/suppl/GSE67785_RAW.tar','120931a2dadbab2dc555ee4d4f378bb6960a9a1335291a6849488f38e163d68f')

def order67785():
    pairs={}
    samples = acquire(*META).read_text(encoding='utf8').split('^SAMPLE = ')[1:]
    for s in samples:
        d=dict(re.findall(r'^!Sample_characteristics_ch1 = ([^:]+): (.*)',s,re.M))
        key=int(d['patient']), d['group']
        assert key not in pairs
        assert f"!Sample_title = Patient {key[0]} ({key[1]}," in s
        site={'PP':'lesional', 'PN':'uninvolved normal'}[key[1]]
        assert f'!Sample_description = {site} skin from psoriasis patient' in s
        f=re.search(r'^!Sample_supplementary_file_1 = .*/(.*)',s,re.M)[1]
        assert f.startswith(s.splitlines()[0]+'_') and '!Sample_library_strategy = RNA-Seq' in s
        pairs[key] = f
    keys=[(i,g) for g in ('PP','PN') for i in range(1,15)]
    assert set(pairs)==set(keys) and len(set(pairs.values()))==28
    return [pairs[k] for k in keys]

def prepare():
    if not __debug__:raise RuntimeError('Run without -O')
    order=order67785()
    with tarfile.open(acquire(*TABLE),mode='r:') as tar:
        assert sorted(tar.getnames())==sorted(order)
        rows=[]
        for f in order:
            assert tar.getmember(f).isfile()
            with io.TextIOWrapper(gzip.GzipFile(fileobj=tar.extractfile(f)),encoding='utf-8') as stream:
                data=csv.reader(stream,delimiter=' ')
                assert next(data)==['gene_symbol','FPKM','count']
                records=list(data)
                assert all(len(r)==3 and r[2].isdigit() for r in records)
                labels=[r[0] for r in records]
                if not rows: names=labels
                assert labels==names
                rows.append([int(r[2]) for r in records])
    matrix=np.array(rows,dtype=np.int64)
    d=len(names)
    assert matrix.shape==(28,d) and d==25272 and len(set(names))==d
    assert np.all((matrix>=0)&(matrix<2**31)) and np.all(matrix.sum(1)>0)
    z=np.ascontiguousarray(matrix,dtype='<i4')
    assert len({sha(row.tobytes()) for row in z})==28
    OUT.mkdir(exist_ok=True)
    z.tofile(OUT/'67785.bin')
    np.save(OUT/'67785.npy',np.asarray(names,dtype='U'))
    (OUT/'67785.cfg').write_bytes(f'67785 1 14 {d} {d} 1\n'.encode())
    got={f.name:sha(f.read_bytes()) for f in sorted(OUT.glob('67785.*'))}
    pin=HERE/'inputs67785.sha256'
    if pin.exists():
        assert got=={name:digest for digest,name in (line.split() for line in pin.read_text().splitlines())}
    for name,digest in got.items(): print(digest,name)
if __name__=='__main__':
    prepare()

