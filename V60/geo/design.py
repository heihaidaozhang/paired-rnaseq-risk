"""Review supplementary hits using the GEO Overall design field where available."""
from screen import *
import threading,concurrent.futures
def design(j):
    p=cache/(j+'.soft')
    if not p.exists():
        r=requests.get('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi',params=dict(acc=j,targ='self',form='text',view='brief'),timeout=12)
        r.raise_for_status()
        p.write_bytes(r.content)
    t=p.read_text(encoding='utf8',errors='replace')
    return ' '.join(v for v in t.splitlines() if v.startswith('!Series_overall_design'))
def run():
    pool=concurrent.futures.ThreadPoolExecutor(max_workers=5)
    jobs={}
    for i in csv.DictReader((root/'review144.csv').open(encoding='utf8')):
        j=i['series']
        jobs[j]=pool.submit(design,j)
        if not (cache/(j+'.soft')).exists():time.sleep(.45)
    for j,v in jobs.items():
        try:s=v.result()
        except Exception:s=''
        print(j,len(s),bool(re.search('psoria',s,re.I)),flush=True)
if __name__=='__main__':run()
