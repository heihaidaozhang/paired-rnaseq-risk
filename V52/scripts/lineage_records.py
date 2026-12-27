"""Optional audit of the public series records behind the expanded provenance review.
This is independent of target fitting. It cannot establish participant identities.
"""
from pathlib import Path as P
import csv,sys,argparse,hashlib,time,urllib.request as u,re,threading,concurrent.futures as cf
def read(file):
    with P(file).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def getseries(e):
    global clock
    assert re.fullmatch(r'GSE[0-9]{4,7}',e)
    local=cache/('S'+e[3:]+'.txt')
    if local.exists():return local.read_bytes()
    if not options.download:raise FileNotFoundError(str(local)+' missing. Use --download for optional network acquisition.')
    url='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+e+'&targ=self&form=text&view=full'
    for j in range(4):
        with lock:
            time.sleep(max(0.,clock-time.monotonic()))
            clock=time.monotonic()+.72
        try:
            with u.urlopen(u.Request(url,headers={'User-Agent':'paired-rnaseq-risk/52'}),timeout=60) as q:
                content=q.read()
            if not content.lstrip().startswith(('^SERIES = '+e).encode()):raise ValueError('No series record')
            local.write_bytes(content)
            return content
        except Exception as e0:
            if j==3:raise
            print('Retry',e,repr(e0)[:80],flush=True);time.sleep(2+3*j)
def fields(e):
    raw=getseries(e)
    data=raw.decode('utf8',errors='replace')
    assert data.strip().splitlines()[0].strip()=='^SERIES = '+e
    values=lambda k:re.findall(r'(?m)^!Series_'+k+' = (.*)',data)
    v=' '.join(values('title')+values('summary')+values('overall_design')+values('relation'))
    return dict(gsm=set(re.findall(r'\bGSM[0-9]+\b',data)),
        projects=set(re.findall(r'\bPRJ[A-Z]+[0-9]+\b',data)),
        pmid=set(s.strip() for s in values('pubmed_id')),
        nct=set(re.findall('(?i)NCT[0-9]{8}',v)),
        series=set('GSE'+x for x in re.findall('(?i)GSE([0-9]{4,7})',v)),
        sha=hashlib.sha256(raw).hexdigest())
def united(seq):return set().union(*list(seq))
def audit():
    fn=location/'lineage_catalogue.csv'; h=read(fn)
    p=read(location/'population_review.csv')
    known={r['series']:r['metadataSHA256'] for r in h}
    assert len(known)==len(h)==321
    study={r['series'] for r in p}
    target=study-{'GSE154200'}
    assert len(target)==11 and set(known)&study=={'GSE154200'}
    sources=read(location/'sources.csv')
    for r in sources:
        match=re.fullmatch('(?:geo|metadata)/S([0-9]+).txt',r['file'])
        if match:
            e='GSE'+match[1]
            if e in known and known[e]!=r['sha256']:print('Different source snapshots',e)
            known[e]=r['sha256']
    assert len(known)==332 and target.issubset(known)
    keys=sorted(known)
    with cf.ThreadPoolExecutor(3) as executor:records=dict(zip(keys,executor.map(fields,keys)))
    checks=[]
    for r in h:
        d=records[r['series']]
        if d['sha']==r['metadataSHA256']:
            for a,b in [('projects','publicProjects'),('pmid','linkedArticles'),('nct','registryMentions')]:
                assert d[a]==set(r[b].split('|'))-{''},(r['series'],a,d[a],r[b])
            assert len(d['gsm'])==int(r['geoSamples'])
    prior=set(known)-target
    pool={k:united(records[e][k] for e in prior) for k in ('gsm','projects','pmid','nct','series')}
    for e in keys:
        d=records[e]
        def overlap(k):
            return len(d[k] & (pool[k] | united(records[q][k] for q in target-{e})))
        matched=bool(e in pool['series'] or d['series']&prior or any(e in records[q]['series'] or q in d['series'] for q in target-{e}))
        checks.append([e, int(e in target),int(known[e]==d['sha']),len(d['gsm']),len(d['projects'])]+
                      ([overlap(k) for k in ('gsm','projects','pmid','nct')]+[int(matched)] if e in target else ['']*5))
    P('checks').mkdir(exist_ok=True)
    with P('checks/public_records.csv').open('w',newline='',encoding='utf8') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['series','scheduledTarget','shaMatch','geoSamples','listedProjects','sharedGSM','sharedProject','sharedPMID','sharedTrial','linkedSeriesFlag'])
        w.writerows(checks)
    missed=[r[0] for r in checks if not r[2]]
    common=[r[0] for r in checks if r[1] and any(r[5:])]
    print('Public series',len(keys),'previous samples',len(pool['gsm']),'previous BioProjects',len(pool['projects']))
    print('Changed records',missed,'target flags',common)
    print('Metadata alone misses population reuse in GSE65832. Read population_review.csv and Supplementary Note 1.')
    if missed or common:raise SystemExit('Inspect the changed or shared records before interpretation.')
    assert len(pool['gsm'])==60115 and len(pool['projects'])==321
    print('PASS series-level metadata only. No check of de-identified people.')
if __name__=='__main__':
    c=argparse.ArgumentParser(description=__doc__)
    c.add_argument('--download',action='store_true',help='Acquire 332 public GEO series descriptions from NCBI into a local cache.')
    c.add_argument('--cache',default='work/public_records')
    c.add_argument('--metadata',default='payload')
    options=c.parse_args()
    if not __debug__:raise SystemExit('Run with assertions enabled.')
    cache=P(options.cache)
    cache.mkdir(exist_ok=True,parents=True)
    location=P(options.metadata)
    clock=0.;lock=threading.Lock()
    audit()
