"""Group SRA hits at BioProject level. Also inspect GEO records typed otherwise."""
from screen import *
from collections import Counter,defaultdict
import html
def records(pattern):
    for p in cache.glob(pattern):
        d=json.loads(p.read_bytes())['result']
        for k in d['uids']:
            yield d[k]
def pick(s,p):
    m=re.search(p,s)
    return html.unescape(m[1]) if m else ''
def project():
 geo=json.loads((cache/'series.json').read_bytes())+list(records('more_*.json'))
 gs=defaultdict(set)
 for s in geo:gs[s['bioproject']].add(s['accession'])
 cols=defaultdict(set)
 titles=defaultdict(Counter)
 labels=defaultdict(list)
 allids=set()
 for s in records('sra_[0-9]*.json'):
    if s['uid'] in allids:continue
    allids.add(s['uid'])
    x=s.get('expxml','')
    code=pick(x,r'<Bioproject>(.*?)</Bioproject>') or pick(x,r'<Study acc="(.*?)"') or 'unknown'
    cols[code].add(s['uid'])
    titles[code][pick(x,r'<Study [^>]*?name="(.*?)"')]+=1
    labels[code].append(pick(x,r'<Title>(.*?)</Title>'))
 print('SRA unique records',len(allids),'projects',len(cols))
 with open(cache/'projects.csv','w',encoding='utf8',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['project','n','geo','title','title_mentions_nonlesion','title_mentions_lesion'])
    for k in sorted(cols,key=lambda k:(-len(cols[k]),k)):
        n=len(cols[k])
        un=sum(bool(re.search('uninvolved|non[-_ ]?les|unaffected|PSN',s,re.I)) for s in labels[k])
        l=sum(bool(re.search(r'lesion|[ _-]LS[ _-]|PSL',s,re.I)) for s in labels[k])
        t=titles[k].most_common(1)[0][0]
        w.writerow([k,n,' '.join(sorted(gs.get(k,[]))),t,un,l])
        if n>=48 and k not in gs:print(k,n,un,l,t[:88])
 print('More GEO size',len(geo))
if __name__=='__main__':project()
