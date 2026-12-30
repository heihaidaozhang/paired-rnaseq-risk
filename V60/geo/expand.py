from screen import *
term='(psoriasis OR psoriatic) AND Homo sapiens[ORGN] AND "rna seq"[Strategy]'
d=get('esearch','sra_tail',db='sra',term=term,retstart=10000,retmax=10000)['esearchresult']
print(len(d['idlist']),d['count'],flush=True)
for j in range(0,len(d['idlist']),350):
    out=get('esummary','sra_'+str(j+10000),db='sra',id=','.join(d['idlist'][j:j+350]))['result']
    print(j,len(out['uids']),flush=True)
