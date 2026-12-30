from screen import *
term='Homo sapiens[ORGN] AND gse[ETYP] AND 48:999999[Number of Samples] AND ((psoriasis OR psoriatic OR secukinumab OR tildrakizumab OR guselkumab OR ixekizumab OR ustekinumab OR brodalumab OR risankizumab OR psoriasiform) OR ((lesional OR nonlesional OR dermatoses OR unaffected OR uninvolved) AND skin))'
d=get('esearch','morehits',db='gds',term=term,retmax=10000)['esearchresult']
ids=[i for i in d['idlist'] if i not in json.loads((cache/'psoriasis.json').read_text())['esearchresult']['idlist']]
print(len(ids),d['count'],flush=True)
for j in range(0,len(ids),42):
    out=get('esummary','more_'+str(j),db='gds',id=','.join(ids[j:j+42]))['result']
    print(j,len(out['uids']),flush=True)
