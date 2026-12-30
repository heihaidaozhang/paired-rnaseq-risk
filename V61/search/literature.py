"""Supplementary Europe PMC screen. Titles and abstracts only."""
import json,csv,time,re,requests
from pathlib import Path
root=Path(__file__).resolve().parent
c=root.parent/'cache';c.mkdir(exist_ok=True)
query='TITLE_ABS:psoria* AND (TITLE_ABS:nonlesional OR TITLE_ABS:"non-lesional" OR TITLE_ABS:uninvolved OR TITLE_ABS:"paired skin" OR TITLE_ABS:"skin biopsies") AND (TITLE_ABS:"RNA sequencing" OR TITLE_ABS:"RNA-seq" OR TITLE_ABS:"RNAseq" OR TITLE_ABS:transcriptom*)'
def abstracts():
    d={};mark='*'
    for i in range(30):
        f=c/('abstracts%d.json'%i)
        if not f.exists():
            data=requests.get('https://www.ebi.ac.uk/europepmc/webservices/rest/search',params=dict(query=query,format='json',pageSize=100,cursorMark=mark,resultType='core'),timeout=60)
            data.raise_for_status()
            f.write_bytes(data.content)
        x=json.loads(f.read_bytes())
        for j in x['resultList']['result']:
            d[j['source']+j['id']]=j
        print(len(d),x['hitCount'],flush=True)
        if 'nextCursorMark' not in x or x['nextCursorMark']==mark or len(d)>=x['hitCount']:break
        mark=x['nextCursorMark'];time.sleep(.45)
    assert len(d)==x['hitCount']
    return d
if __name__=='__main__':
    entries=abstracts()
    with (c/'literature.tsv').open('w',encoding='utf8',newline='') as f:
        for k,v in entries.items():
            s=v['title']+' '+v.get('abstractText','')
            numbers=re.findall(r'\b[1-9][0-9]{1,3}\b',s)
            if not any(int(n)>=24 for n in numbers):continue
            print(k,v['pubYear'],v.get('doi',''),v['title'][:130],file=f,sep='\t')
