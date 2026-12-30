from screen import *
for k in sys.argv[1:]:
    p=cache/(k+'.tsv')
    if p.exists():continue
    try:
        r=requests.get('https://www.ebi.ac.uk/ena/portal/api/search',params={'result':'sample','query':'study_accession="'+k+'"','fields':'sample_accession,sample_alias,sample_title,description,first_public','limit':0,'format':'tsv'},timeout=35)
        print(k,r.status_code,len(r.text),r.text[:160],flush=True)
        if r.status_code==200:p.write_bytes(r.content)
    except Exception as e:print(repr(e)[:200],flush=True)
