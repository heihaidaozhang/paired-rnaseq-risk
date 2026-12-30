"""Study-level overlap review using public GEO records. No expression matrices."""
import re,itertools,csv,time,urllib.request
from pathlib import Path
from hashlib import sha256
root=Path(__file__).resolve().parent
prior='154200 177040 137143 193677 141221 116006 244679 283313 306437 137430 141571 65832 121212 197056 157194 268958 277961 330551 193309 151243 155176 311770 66511 67785 54456 63979'.split()
new='249027 213761 147704 300278'.split()
def record(e,kind):
    n=kind+e+'.txt'
    p=root/'cache'/n
    if not p.is_file():
        p.parent.mkdir(exist_ok=True)
        url=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE{e}&targ='+('self' if kind=='S' else 'gsm')+'&form=text&view=full'
        for i in range(5):
            try:
                with urllib.request.urlopen(url,timeout=120) as r: data=r.read()
                assert data.startswith(b'^SERIES' if kind=='S' else b'^SAMPLE')
                p.write_bytes(data)
                time.sleep(1)
                break
            except (OSError,AssertionError):
                if i==4: raise
                time.sleep(2**i)
    return p.read_bytes().decode('utf8')
def audit():
    if not __debug__:raise RuntimeError('Run without -O')
    by={}
    rows=[]
    for e in new+prior:
        data='\n'.join(record(e,kind) for kind in ('I','S'))
        count=[]
        ids=set()
        for prefix in ('GSM','SAMN','SRX','PRJNA'):
            tags=set(re.findall(r'\b'+prefix+r'\d+\b',data))
            count.append(len(tags))
            ids |= tags
        assert count[0]>0
        by[e]=ids
        rows.append([e,*count,sha256('\n'.join(sorted(ids)).encode()).hexdigest()])
    for e,f in itertools.combinations(new+prior,2):
        if e in new and by[e]&by[f]:
            raise ValueError(f'Review shared public identifiers between GSE{e} and GSE{f}')
    with (root/'identifier_audit.csv').open('r',encoding='ascii') as f:
        expected=list(csv.reader(f))[1:]
    assert expected==[list(map(str,row)) for row in rows]
    print('Verified public identifiers',len(rows),'series')
if __name__=='__main__':audit()
