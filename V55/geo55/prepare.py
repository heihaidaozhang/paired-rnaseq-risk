"""Rebuild paired inputs from immutable public downloads. No target comparisons."""
from pathlib import Path as P
import os,sys,re,hashlib,gzip,csv,time,urllib.request,collections
import numpy as np,pandas as pd
root=P(__file__).resolve().parent
out=root/'inputs'
out.mkdir(exist_ok=True)
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def acquire(r):
 f=root/r['name']
 if not f.exists():
  q=bytearray()
  for k in range(9):
   try:
    headers={'Range':'bytes=%d-'%len(q)} if q else {}
    req=urllib.request.Request(r['url'],headers=headers)
    with urllib.request.urlopen(req,timeout=180) as stream:
     if stream.status==200:q.clear()
     elif stream.status!=206 or not stream.headers['Content-Range'].startswith('bytes %d-'%len(q)):raise ValueError(r['name'])
     while True:
      piece=stream.read(32768)
      if not piece:break
      q.extend(piece)
   except OSError:
    if k==8 and len(q)<int(r['bytes']):raise
   if len(q)>=int(r['bytes']):break
   time.sleep(2+k)
  if hashlib.sha256(q).hexdigest()!=r['sha256']:raise ValueError("Public file version changed or incomplete "+str(f))
  f.write_bytes(q)
 if sha(f)!=r['sha256']:raise ValueError("Checksum mismatch "+str(f))
 return f
def getmap():
 p=root/'symbol54.tsv.gz'
 if not p.exists() and os.getenv('GENE54'):
  gene=P(os.environ['GENE54'])
  assert sha(gene)=='2fbd54440bd990977a345038290a632dcdc84514a785dd6f95d8994719162047'
  a=pd.read_csv(gene,sep='\t',dtype=str,quoting=3,keep_default_na=False)
  a['ens']=a.dbXrefs.str.extract('Ensembl:(ENSG[0-9]+)',expand=False)
  a=a.dropna(subset=['ens']).drop_duplicates('ens',keep=False)
  p.write_bytes(gzip.compress(a[['ens','Symbol']].to_csv(index=False,sep='\t',lineterminator='\n').encode(),mtime=0))
 assert sha(p)=='9d411ae55745a1f58de4f6974932a41d4a8bf14ab66f0f8df9550dfe348c0df3'
 return pd.read_csv(p,sep='\t',dtype=str,keep_default_na=False).set_index('ens').Symbol
def load(e,s,c):
 h=pd.read_csv(c,index_col=0,sep=',' if e=='155176' else '\t')
 assert h.columns.is_unique and h.index.is_unique
 keys=collections.defaultdict(dict);seen=set()
 for z in s.read_text(encoding='utf8').split('^SAMPLE = ')[1:]:
  title=re.search('!Sample_title = (.*)',z)[1]
  attrs=dict(re.findall(r'^!Sample_characteristics_ch1 = ([^:]+): (.*)',z,re.M))
  if e=='151243':
   v=re.fullmatch(r'HidradenitisSuppurativa_(\d+)([LN])',title)
   key=int(v[1]);site=v[2]
   assert attrs['patient_id']=='HS_'+str(key).zfill(2) and attrs['tissue_type']==dict(L='Lesion',N='Perilesion')[site]
   col,=[k for k in h.columns if k.startswith(title+'_S')]
  elif e=='155176':
   v=re.fullmatch(r'(\d+)_(Lesional|Nonlesional)_(PRE|TxNaive)',title)
   if not v:continue
   key=int(v[1]);site=v[2][0];col=title
   assert attrs['tissue type'].replace('-','').lower()==v[2].lower()
  elif e=='311770':
   if not re.search(', (lesional|healthy) skin biopsy$',title):continue
   key=(int(re.search(r'VP-(\d+)',title)[1]),re.search(r'VP-[^,]+',title)[0])
   site='L' if ', lesional' in title else 'N'
   col=re.search('!Sample_description = Library name: (.*)',z)[1]
   assert int(re.search(r'VP_(\d+)',col)[1])==key[0]
   assert ('_lesioneel' if site=='L' else '_gezond') in col,(key,site,col)
  assert col in h and col not in seen and site not in keys[key]
  seen.add(col);keys[key][site]=col
 ids=sorted(k for k in keys if set(keys[k])=={'L','N'})
 if e=='311770':assert len(set(k[0] for k in ids))==len(ids)
 if e=='155176':assert all(keys[k]['L'].split('_')[-1]==keys[k]['N'].split('_')[-1] for k in ids)
 n=len(ids);assert n=={'151243':20,'155176':20,'311770':24}[e]
 z=h[[keys[k][site] for site in 'LN' for k in ids]].values.T
 assert np.array_equal(z,z.astype('<i4')) and (z>=0).all() and (z.sum(1)>0).all()
 assert len(set(hashlib.sha256(x.astype('<i4').tobytes()).digest() for x in z))==2*n
 names=np.array(pd.Series(h.index,dtype=str).str.split('.',regex=False).str[0].map(getmap()).fillna(''),dtype='U')
 d=len(names)
 np.ascontiguousarray(z,dtype='<i4').tofile(out/(e+'.bin'))
 np.save(out/(e+'.npy'),names)
 (out/(e+'.cfg')).write_bytes(f'{e} 1 {n} {d} {d} 1\n'.encode())
 print(e,n,d,flush=True)
if __name__=='__main__':
 files=list(csv.DictReader((root/'sources.csv').open()))
 for e in sorted({r['study'] for r in files}):
  f={r['type']:acquire(r) for r in files if r['study']==e}
  load(e,f['samples'],f['counts'])


