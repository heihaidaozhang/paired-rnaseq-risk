"""Query NCBI GEO series and inspect size before assessing clinical eligibility. No expression values."""
from pathlib import Path
import time,json,re,csv,sys,requests
from hashlib import sha256
root=Path(__file__).resolve().parent
cache=root/'cache'
cache.mkdir(exist_ok=True)
def get(method,label,**kwargs):
    f=cache/(label+'.json')
    if not f.exists():
        url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'+method+'.fcgi'
        for i in range(4):
            try:
                time.sleep(.45+3*i)
                r=requests.get(url,params=dict(retmode='json',**kwargs),timeout=24)
                r.raise_for_status()
                d=r.json()
                if 'error' in d:raise ValueError(d['error'])
                f.write_bytes(r.content)
                break
            except Exception as e:
                print('retry',label,repr(e)[:125],flush=True)
                if i==3:raise
    return json.loads(f.read_bytes())
def screen():
    term='(psoriasis OR psoriatic) AND Homo sapiens[ORGN] AND gse[ETYP] AND Expression profiling by high throughput sequencing[DataSet Type]'
    d=get('esearch','psoriasis',term=term,db='gds',retmax=1000)['esearchresult']
    assert len(d['idlist'])==int(d['count'])
    print(len(d['idlist']),flush=True)
    rows=[]
    for start in range(0,len(d['idlist']),48):
        ids=d['idlist'][start:start+48]
        data=get('esummary','studies_'+str(start),id=','.join(ids),db='gds')['result']
        for uid in ids:
            s=data[uid]
            if not start and uid==ids[0]:print(str(s)[:680],flush=True)
            rows.append(s)
        print(start,flush=True)
    (cache/'series.json').write_text(json.dumps(rows,ensure_ascii=False),encoding='utf8')
if __name__=='__main__':screen()
