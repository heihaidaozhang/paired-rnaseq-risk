from screen import *
def query():
 term='(psoriasis OR psoriatic) AND Homo sapiens[ORGN] AND "rna seq"[Strategy]'
 d=get('esearch','sra_hits',db='sra',term=term,retmax=10000)['esearchresult']
 print(len(d['idlist']),d['count'],flush=True)
 for j in range(0,len(d['idlist']),220):
    out=get('esummary','sra_'+str(j),db='sra',id=','.join(d['idlist'][j:j+220]))['result']
    print(j,len(out['uids']),flush=True)
if __name__=='__main__':query()
