import pandas as pd,numpy as np,re,sys,gzip
from pathlib import Path
def meta(e):
 d=[]
 for s in Path('geo/I'+e+'.txt').read_text(encoding='utf8').split('^SAMPLE = ')[1:]:
  z=dict(re.findall('Sample_characteristics_ch1 = (.+?): (.+)',s))
  z.update(gsm=s.split('\n')[0],title=re.search('!Sample_title = (.+)',s)[1],src=re.search('!Sample_source_name_ch1 = (.+)',s)[1])
  d.append(z)
 return pd.DataFrame(d)
if __name__=='__main__':
 for e in sys.argv[1:]:
  a=meta(e);print(a.iloc[[0,len(a)//2,-1]].to_string(index=False))
  if e=='184336':
   a['id']=a.title.str.extract('([0-9]+)');print(a.groupby('id').agg({'gender':'nunique','src':'nunique','title':'size'}).groupby(['gender','src','title']).size())
  if e in ('154200','190923'):
   k,b=('patient id','src') if e=='154200' else ('participant_id','visit')
   print(pd.crosstab(a[k],a[b]).groupby(sorted(a[b].unique())).size())
  for p in Path('geo').glob('GSE'+e+'*.gz'):
   with gzip.open(str(p),'rt') as f:print(p,f.readline()[:125],f.readline()[:80])
