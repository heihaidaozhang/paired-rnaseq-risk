"""Refresh metadata counts. Python 3.11 standard library. No expression data.
Run beside screen.csv. The historical file is never overwritten.
Live archive changes and any candidate changes need a fresh manual review.
"""
import concurrent.futures as cf
import csv
import json
import time
import urllib.parse as url
import urllib.request as req
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path

root=Path(__file__).resolve().parent
base='https://www.ebi.ac.uk'
def get(path,params=None):
    target=base+path+('?' + url.urlencode(params,quote_via=url.quote) if params else '')
    for attempt in range(4):
        try:
            with req.urlopen(target,timeout=60) as r:return r.read()
        except OSError:
            if attempt==3:raise
            time.sleep(2**attempt)

def ena(result,query,fields):
    p=dict(result=result,query=query,fields=fields,format='json',limit=0)
    return json.loads(get('/ena/portal/api/search',p))

def runs(ids):
    q='tax_eq(9606) AND library_strategy="RNA-Seq" AND ('+' OR '.join('study_accession="'+i+'"' for i in ids)+')'
    return ena('read_run',q,'study_accession,sample_accession,study_alias')

def attributes(a):
    doc=ET.fromstring(get('/ena/browser/api/xml/'+a))
    return {n.findtext('TAG'):n.findtext('VALUE') for n in doc.findall('.//SAMPLE_ATTRIBUTE')}

if __name__=='__main__':
    ae=set()
    for term in ['psoriasis','psoriatic']:
        r=json.loads(get('/biostudies/api/v1/search',dict(query=term,collection='arrayexpress',pageSize=500)))
        if r['totalHits']!=len(r['hits']):raise RuntimeError('Paginate the updated search')
        ae.update(v['accession'] for v in r['hits'])
    projects=sorted({i['study_accession'] for key in ['study_title','study_description']
                     for i in ena('study',key+'="*psoria*"','study_accession')})
    datasets=defaultdict(set)
    with cf.ThreadPoolExecutor(max_workers=4) as pool:
        for result in pool.map(runs,[projects[j:j+30] for j in range(0,len(projects),30)]):
            for r in result:datasets[r['study_accession']].add(r['sample_accession'])
        meta=list(pool.map(attributes,sorted(datasets.get('PRJNA1291610',[]))))
    print('ArrayExpress total, excluding GEO mirrors',len(ae),sum(not i.startswith('E-GEOD-') for i in ae))
    print('ENA study hits, with records, with >=48 IDs',len(projects),len(datasets),sum(len(x)>=48 for x in datasets.values()))
    print('Spanish study metadata records and generic skin labels',len(meta),sum(x.get('tissue')=='skin_biopsy' for x in meta))
    print('Available metadata fields',sorted(set().union(*(x.keys() for x in meta))))
    live={j:'' for j in ae}
    live.update({i:str(len(datasets.get(i,()))) for i in projects})
    with (root/'screen.csv').open(encoding='utf8') as f:
        old={r['accession']:r['unique_sample_ids'] for r in csv.DictReader(f)}
    changes=sorted(k for k in live.keys()|old.keys() if live.get(k)!=old.get(k))
    print('Added, missing or changed accession counts',len(changes))
    for k in changes: print(k,old.get(k),live.get(k))
