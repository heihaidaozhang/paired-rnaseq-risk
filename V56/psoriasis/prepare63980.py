"""Harmonized NCBI gene counts for the GSE63980 psoriasis cohort."""
import csv,gzip,re
import numpy as np
from prepare import HERE, OUT, acquire, sha

META={'54456':'00059da87655a7eedb57f66744e5bf91812c9cee566521e3231432f54d8880ca',
      '63979':'d021a37b2a6a0cad2d1c742af3669fa0233680efae6c804e597eb576464fc447'}
TABLE={'54456':'9a3b9fa434162867264c80913681bf20b5e1d638a477c4e2271a98e7719691ce',
       '63979':'298ffc7570ba9d04191a31f38ee40ff49b199f47af32eeefee92e4306ebbb60b'}
ANNOT=('Human.GRCh38.p13.annot.tsv.gz','https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts/annot/Human.GRCh38.p13.annot.tsv.gz',
       'a0b6ff49b0851334c709edbd52ae9c80ae998d66d9a30185de364ffb4a59efea')

def meta(e):
    url=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE{e}&targ=gsm&form=text&view=full'
    samples=acquire('I'+e+'.txt',url,META[e]).read_text(encoding='utf8').split('^SAMPLE = ')[1:]
    assert len(samples)=={'54456':174,'63979':42}[e]
    ids={}
    for s in samples:
        assert '!Sample_series_id = GSE63980' in s
        assert '!Sample_platform_id = GPL9052' in s
        site={'54456':'lesional psoriatic skin','63979':'Uninvolved skin'}[e]
        if f'!Sample_characteristics_ch1 = tissue type: {site}' not in s:continue
        title=re.search(r'^!Sample_title = (.*)',s,re.M)[1]
        if e=='63979':
            assert re.fullmatch(r'M[0-9]+_uninvolved',title)
            title=title.split('_')[0]
        assert title not in ids
        ids[title]=s.splitlines()[0]
    return ids

def pairs():
    a,b=meta('54456'),meta('63979')
    assert len(a)==92 and len(b)==27 and set(b)<=set(a)
    seq=sorted(b,key=lambda t:int(t[1:]))
    assert len(set(int(t[1:]) for t in seq))==27
    return [a[i] for i in seq],[b[i] for i in seq]

def counts(e,ids):
    f=f'GSE{e}_raw_counts_GRCh38.p13_NCBI.tsv.gz'
    url=f'https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE{e}&format=file&file={f}'
    tab=acquire(f,url,TABLE[e])
    rows={}
    with gzip.open(tab,'rt',encoding='utf8',newline='') as h:
        records=csv.reader(h,delimiter='\t',quoting=csv.QUOTE_NONE)
        head=next(records)
        assert head[0]=='GeneID' and len(head)==len(set(head))
        assert len(head)=={'54456':172,'63979':43}[e]
        cols=[head.index(x) for x in ids]
        for rec in records:
            assert len(rec)==len(head) and rec[0] not in rows
            rows[rec[0]]=[int(rec[i]) for i in cols]
    return rows

def prepare():
    if not __debug__:raise RuntimeError('Run without -O')
    l,n=pairs()
    a,b=counts('54456',l),counts('63979',n)
    with gzip.open(acquire(*ANNOT),'rt',encoding='utf8') as h:
        assert h.readline().startswith('GeneID\tSymbol\t')
        mapping=dict(row.split('\t',2)[:2] for row in h)
    assert len(mapping)==39376 and set(a)==set(b)==set(mapping)
    # Preserve lesion file order, align every other component by GeneID.
    names=[mapping[k] for k in a]
    matrix=np.array([a[k]+b[k] for k in a],dtype=np.int64).T
    d=len(names)
    assert matrix.shape==(54,d) and np.all((matrix>=0)&(matrix<2**31)) and np.all(matrix.sum(1)>0)
    z=np.ascontiguousarray(matrix,dtype='<i4')
    assert len({sha(row.tobytes()) for row in z})==54
    OUT.mkdir(exist_ok=True)
    z.tofile(OUT/'63980.bin')
    np.save(OUT/'63980.npy',np.asarray(names,dtype='U'))
    (OUT/'63980.cfg').write_bytes(f'63980 1 27 {d} {d} 1\n'.encode())
    got={f.name:sha(f.read_bytes()) for f in sorted(OUT.glob('63980.*'))}
    pin=HERE/'inputs63980.sha256'
    if pin.exists():
        assert got=={name:digest for digest,name in (line.split() for line in pin.read_text().splitlines())}
    for name,digest in got.items(): print(digest,name)
if __name__=='__main__':
    prepare()
