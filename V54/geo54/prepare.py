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
 rows=[]
 for z in s.read_text(encoding='utf8').split('^SAMPLE = ')[1:]:
  title=re.search(r'^!Sample_title = (.*)',z,re.M)[1]
  d=dict(re.findall(r'^!Sample_characteristics_ch1 = ([^:]+): (.*)',z,re.M))
  if e=='197056':
   if d['timepoint']!='BL':continue
   key=d['individual'];arm=d['tissue']
   assert title==f'SubjectID {key}, {arm} skin, BL'
   col=re.search('!Sample_description = column "(.*?)" in counts.matrix',z)[1]
  elif e=='277961':
   if d['cohort number']!='1' or d['timepoint']!='0' or d['sample type']=='HC':continue
   a,b=int(d['cohort number']),int(d['subject number']);key=f'{a}_{b:06d}';arm=d['sample type']
   assert title==f'SAMPLE_{a:02d}_{b:06d}_W0_{arm}'
   arm={'TL':'LS','NL':'NL'}[arm];col=title
  elif e=='268958':
   if d['timepoint']!='BL':continue
   assert d['condition']=='Psoriasis'
   key=d['subjectid']
   arm={'Lesional skin':'LS','non-lesional skin':'NL'}[d['tissue']]
   col=re.search('!Sample_description = (.*)',z)[1]
   assert title==col+', '+d['tissue']
  elif e=='157194':
   if d['timepoint']!='baseline (m0)':continue
   key=d['patient id']
   assert title.startswith(key+'_')
   arm={'AL':'LS','AN':'NL'}[title.split('_')[2]]
   col=title
  else:raise ValueError(e)
  rows.append((key,arm,col))
 a=pd.DataFrame(rows,columns=['id','arm','col'])
 t=a.pivot(index='id',columns='arm',values='col').dropna().sort_index()
 n=len(t);assert n==dict(zip(['197056','157194','277961','268958'],[37,54,15,35]))[e];print(e,n,flush=True)
 cols=t.LS.tolist()+t.NL.tolist()
 assert len(set(cols))==len(cols)
 h=pd.read_csv(c,sep=' ' if e=='268958' else '\t',index_col=0,keep_default_na=False)
 if e=='197056':h.columns=[re.sub('_L[0-9]+$','',k) for k in h.columns]
 assert h.columns.is_unique
 missing=set(cols)-set(h.columns)
 assert not missing,len(missing)
 z=h[cols].values.T
 assert np.isfinite(z).all() and (z>=0).all() and np.array_equal(z,z.astype('<i4')) and (z.sum(1)>0).all()
 assert len(set(hashlib.sha256(t.astype('<i4').tobytes()).digest() for t in z))==len(cols)
 names=np.array(pd.Series(h.index,dtype=str).str.split('.',regex=False).str[0].map(getmap()).fillna(''),dtype='U')
 assert len(names)==z.shape[1] and sum(names!='')>12000
 d=len(names)
 np.ascontiguousarray(z,dtype='<i4').tofile(out/(e+'.bin'))
 np.save(out/(e+'.npy'),names)
 (out/(e+'.cfg')).write_bytes(f'{e} 1 {n} {d} {d} 1\n'.encode())
 print(e,d,'with symbol',sum(names!=''),flush=True)
def main():
 files=list(csv.DictReader((root/'sources54.csv').open()))
 for e in sorted({r['study'] for r in files}):
  if sys.argv[1:] and e not in sys.argv[1:]:continue
  f={r['type']:acquire(r) for r in files if r['study']==e}
  load(e,f['samples'],f['counts'])
  for row in (root/'expected54.sha256').read_text().splitlines():
   digest,rel=row.split('  ')
   if rel.startswith(e+'.'):assert sha(out/rel)==digest,rel
  print('Verified',e,flush=True)
if __name__=='__main__':main()
