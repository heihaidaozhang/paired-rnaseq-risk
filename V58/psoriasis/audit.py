"""Compare linked public identifiers to historical series. No molecular data."""
from pathlib import Path as P
import re,os,time,csv,urllib.request,hashlib
from prepare import HERE,CACHE,psort,fat
OLD='154200 177040 137143 193677 141221 116006 244679 283313 306437 137430 141571 65832 121212 197056 157194 268958 277961 330551 193309 151243 155176 311770 66511 67785 54456 63979 63980 77314 138485 144269 156451 249027 213761 147704 300278'.split()
def record(e,k):
    f=k+e+'.txt'
    p=CACHE/f
    prior=P(os.getenv('V57_METADATA',str(CACHE)))/f
    if not p.exists() and prior.is_file():p=prior
    if not p.exists():
        t='self' if k=='S' else 'gsm'
        url=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE{e}&targ={t}&form=text&view=full'
        for i in range(5):
            try:
                with urllib.request.urlopen(url,timeout=100) as r:data=r.read()
                assert data.startswith(b'^SAMPLE' if k=='I' else b'^SERIES')
                p.write_bytes(data);time.sleep(.6)
                break
            except (OSError,AssertionError):
                if i==4:raise
                time.sleep(2**i)
    return p.read_text(encoding='utf8')
def ids(text):return set(re.findall(r'\b(?:GSM|SAMN|SAMEA|SAMD|SRX|ERX|DRX|PRJNA|PRJEB|PRJDB|NCT)\d+\b',text))
def audit():
    assert __debug__ and len(set(OLD))==35
    psort();fat()
    ps=ids((CACHE/'mtab.tsv').read_text(encoding='utf8'))
    assert not ps
    new=ids(record('287022','I')+'\n'+record('287022','S'))|{'NCT03055494'}
    assert 'PRJNA1210993' in new
    rows=[]
    for e in OLD:
        rec=record(e,'I')+'\n'+record(e,'S')
        tokens=ids(rec)
        assert any(x.startswith('GSM') for x in tokens)
        f=bool(re.search(r'\bPSORT(?:-[DR])?\b|Psoriasis Stratification to Optimise Relevant Therapy|E-MTAB-14509|ObePso',rec,re.I))
        assert not f and not new&tokens,(e,f,new&tokens)
        rows.append([e,len(tokens),hashlib.sha256('\n'.join(sorted(tokens)).encode()).hexdigest(),len(new&tokens),int(f)])
    with (HERE/'identifier_audit.csv').open(encoding='utf8') as r:
        assert [list(map(str,row)) for row in rows]==list(csv.reader(r))[1:]
    print('No shared accessible identifiers with GSE287022 or explicit PSORT/ObePso indicators across',len(rows),'prior GEO records.')
    print('PSORT has no shared GEO identifier system. The two PSORT baseline participant sets are internally disjoint.')
if __name__=='__main__':audit()
