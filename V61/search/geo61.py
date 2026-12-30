"""Inspect direct GEO child series and search human skin records without requiring disease keywords."""
from pathlib import Path
import csv,time,re,sys,requests,json,os
from concurrent.futures import ThreadPoolExecutor
root=Path(__file__).resolve().parent
cache=root.parent/'cache';cache.mkdir(exist_ok=True)
src=Path(os.getenv("PREVIOUS_GEO",root/'prior'))
def get(name,url,**args):
    p=cache/name
    if not p.exists():
        for i in range(3):
            try:
                r=requests.get(url,params=args,timeout=22);r.raise_for_status()
                if name.endswith('.json'):
                    contents=r.json()
                    assert not contents.get('error')
                else:assert r.text.startswith('^SERIES')
                p.write_bytes(r.content)
                break
            except Exception:
                if i==2:raise
                time.sleep((i+1)*3)
    return p.read_text(encoding='utf8',errors='replace')
def soft(k):
    return get(k+'.soft','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi',acc=k,targ='self',form='text',view='brief')
def pool(items):
    with ThreadPoolExecutor(max_workers=6) as ex:
        jobs={}
        for k in sorted(items):
            jobs[k]=ex.submit(soft,k)
            if not (cache/(k+'.soft')).exists():time.sleep(.48)
        for k,f in jobs.items():
            try:yield k,f.result()
            except Exception as exc:print('missing',k,str(exc)[:130],flush=True)
def search(name,term):
    data=json.loads(get(name+'.json','https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',retmode='json',db='gds',term=term,retmax=10000))['esearchresult']
    ids=data['idlist'];assert len(ids)==int(data['count'])
    return ids
def summary(ids,name):
    for j in range(0,len(ids),38):
        p=name+'_'+str(j)+'.json'
        if not (cache/p).exists():time.sleep(.47)
        r=json.loads(get(p,'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',retmode='json',db='gds',id=','.join(ids[j:j+38])))['result']
        assert set(r['uids'])==set(ids[j:j+38])
        for uid in r['uids']:yield r[uid]
        print(j,len(ids),flush=True)
def csvs(f):return list(csv.DictReader(f.open(encoding='utf8')))
def dump(name,items):
    with (root/name).open('w',encoding='utf8',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(items[0]),lineterminator='\n');w.writeheader();w.writerows(items)
broad='Homo sapiens[ORGN] AND gse[ETYP] AND 48:999999[Number of Samples] AND Expression profiling by high throughput sequencing[DataSet Type] AND (skin OR cutaneous OR dermatosis OR dermatoses OR dermatit* OR epidermis OR epidermal OR plaque OR dermal OR keratinocyte OR keratinocytes OR IL-17 OR IL-23 OR IL17 OR IL23 OR PsO OR psoriasis OR psoriatic OR psoriasiform OR biologic OR PASI)'
prior={i['series'] for i in csvs(src/'geo_series.csv')}
def studyurl(j):return 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+j
def children():
    parents={i['series'] for i in csvs(src/'review144.csv') if i['summary_type']=='super-series pointer'}
    links={k:re.findall(r'!Series_relation = SuperSeries of: (GSE[0-9]+)',s) for k,s in pool(parents)}
    assert len(parents)==len(links)==39
    union=set(sum(links.values(),[]))
    print('linked',len(links),len(union),'series with no link',[k for k in links if not links[k]],flush=True)
    child=dict(pool(union))
    rows=[]
    for p,cs in links.items():
        for k in sorted(set(cs)):
            if k not in child:continue
            s=child[k]
            n=len(re.findall('!Series_sample_id',s))
            human='!Series_sample_taxid = 9606' in s
            assay='!Series_type = Expression profiling by high throughput sequencing' in s
            flag=bool(re.search(r'psoria|\bPsO\b|\bPASI\b|secukinumab|ixekizumab|ustekinumab|guselkumab|risankizumab',s,re.I))
            rows.append(dict(parent=p,child=k,records=n,human=int(human),HTseq=int(assay),psoriasis_signal=int(flag),already_listed=int(k in prior),source=studyurl(k)))
            if flag or (n>=48 and human and assay):print(k,n,re.search(r'!Series_title = (.*)',s)[1][:140],flag)
    dump('children.csv',rows)
    assert len(child)==len(union)
def wide():
    ids=search('broad',broad)
    print('search hits',len(ids),flush=True)
    data=list(summary(ids,'broad'))
    (cache/'wide.json').write_text(json.dumps(data,ensure_ascii=False),encoding='utf8')
    print('unique series',len(set(i['accession'] for i in data)-prior))
if __name__=='__main__':
    children()
    wide()
