"""Post-screening review of independent public identifiers and donor proxy."""
import re,statistics,collections,csv,hashlib
from pathlib import Path
from audit import record,new,prior,root
def main():
    old=prior+'77314 138485 144269 156451'.split()
    assert not set(old)&set(new)
    seen={}
    rows=[]
    for e in new+old:
        text='\n'.join(record(e,k) for k in ('I','S'))
        token=set(re.findall(r'\b(?:GSM|SAMN|SRX|PRJNA|SAMEA|SAMD|ERX|DRX)\d+\b',text))
        assert any(x.startswith('GSM') for x in token)
        seen[e]=token
        rows.append([e,len(token),hashlib.sha256('\n'.join(sorted(token)).encode()).hexdigest()])
    for x in new:
        assert not any(seen[x]&seen[k] for k in seen if x!=k)
    d=collections.defaultdict(set)
    for s in record('300278','I').split('^SAMPLE = ')[1:]:
        token=re.search(r'!Sample_title = Naevi and adjacent skin, sample ID: ([^_]+)_',s)[1]
        d[token].add((re.search(r'gender: (\w)',s)[1],int(re.search(r'age: (\d+)',s)[1])))
    assert len(d)==24 and all(len(x)==1 for x in d.values())
    info=[next(iter(x)) for x in d.values()]
    assert statistics.median(t[1] for t in info)==56.5
    assert collections.Counter(t[0] for t in info)==dict(M=17,F=7)
    print('No shared identifiers across',len(new),'new and',len(old),'previous series')
    print('GSE300278 gives 24 prefix groups, median age 56.5, 17 men and 7 women')
    print('Aggregate identifier audit',hashlib.sha256(str(rows).encode()).hexdigest())
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    main()
