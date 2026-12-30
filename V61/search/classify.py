"""Read geo61.py and literature.py metadata and assign flags. No gene expression values."""
import re,json,csv
from geo61 import root,cache,dump,studyurl,csvs,prior
from literature import abstracts
signal=r'psoria|\bPsO\b|\bPASI\b|\bPSO\d+|\bPsA\b|etanercept|secukinumab|ixekizumab|ustekinumab|guselkumab|risankizumab|brodalumab|deucravacitinib|tildrakizumab|bimekizumab|icotrokinra|zasocitinib|envudeucitinib'
other=r'\blesional\b|non-?lesion|uninvolved|unaffected skin|dermatoses|inflammatory skin diseases?|inflammatory dermatos|chronic plaque|autoinflammatory skin|immune-mediated skin|skin inflammation'
def screen():
    records=json.loads((cache/'wide.json').read_bytes())
    children={r['child'] for r in csvs(root/'children.csv')}
    result=[]
    for item in records:
        k=item['accession']
        s=' '.join([item['title'],item['summary'],*[i['title'] for i in item['samples']]])
        in_prior=int(k in prior)
        in_child=int(k in children)
        a=int(bool(re.search(signal,s,re.I)))
        b=int(bool(re.search(other,s,re.I)))
        if not in_prior and not in_child and (a or b):
            print(k,item['n_samples'],a,b,item['title'][:132])
        result.append(dict(series=k,records=item['n_samples'],in_prior=in_prior,in_children=in_child,
                           disease_or_drug_screen=a,lesion_or_inflammation_screen=b,source=studyurl(k)))
    dump('broad.csv',sorted(result,key=lambda x:x['series']))
def papers():
    result=[]
    for k,v in sorted(abstracts().items()):
        s=v['title']+' '+v.get('abstractText','')
        num=int(bool(re.search(r'\b(?:2[4-9]|[3-9][0-9]|[1-9][0-9]{2,3})\b',s)))
        assay=int(bool(re.search('RNA[- ]?seq',s,re.I)))
        result.append(dict(reference=k,year=v.get('pubYear',''),size_term=num,rnaseq_term=assay,source='https://doi.org/'+v['doi'] if v.get('doi') else 'https://europepmc.org/article/'+v['source']+'/'+v['id']))
    dump('papers.csv',result)
if __name__=='__main__':
    papers()
    screen()
