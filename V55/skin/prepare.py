"""Rebuild paired inputs from immutable public downloads. No target comparisons."""
from pathlib import Path as P
import sys,re,hashlib,gzip,csv,time,urllib.request,collections
import numpy as np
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

def read330551(meta,counts):
 """Return patients in ascending numeric order, one library per patient and site."""
 pairs=collections.defaultdict(dict)
 labs=set()
 for z in meta.read_text(encoding='utf8').split('^SAMPLE = ')[1:]:
  lab=re.search(r'!Sample_description = Library name: (\S+)',z)[1]
  assert lab not in labs
  labs.add(lab)
  d=dict(re.findall('!Sample_characteristics_ch1 = ([^:]+): (.*)',z))
  if d['time']!='Visit 3/BL':continue
  assert d['tissue']=='Skin biopsy'
  assert all(t in z for t in ['!Sample_instrument_model = NextSeq 500','!Sample_library_strategy = RNA-Seq','!Sample_platform_id = GPL18573'])
  site={'Lesion':'LS','Non Lesion':'NL'}[d['tissue type']]
  kind=re.search(r', Biopsy (Gene|Hist),',z)[1]
  key=int(re.fullmatch(r'Patient (\d+)',d['patient'])[1])
  assert site not in pairs[key]
  pairs[key][site]=(lab,kind,d['treatment'])
 keep=sorted(k for k,q in pairs.items() if len(q)==2)
 assert len(labs)==174 and len(pairs)==38 and len(keep)==19
 assert all(pairs[k]['LS'][1:]==pairs[k]['NL'][1:] for k in keep)
 assert collections.Counter(pairs[k]['LS'][1] for k in keep)=={'Gene':15,'Hist':4}
 order=[pairs[k][site][0] for site in ('LS','NL') for k in keep]
 with gzip.open(counts,'rb') as stream:
  head=stream.readline()
  assert all(x in head for x in (b'LP0162-1325-BGZ',b'featureCounts v1.6.4',b'gene_id',b'exon'))
  cols=stream.readline().decode().strip().split('\t')
  assert cols[:6]==['Geneid','Chr','Start','End','Strand','Length']
  blocks=collections.defaultdict(list)
  cols=cols[6:]
  assert len(cols)==len(set(cols))==4872
  for i,col in enumerate(cols):
   label=re.fullmatch(r'(PRL-2019-006-\d+(?:-di)?)_S\d+_L00[1-4]_R1_\d+\.bam',col)[1]
   blocks[label].append(i)
  assert set(blocks)==labs and all(len(v)==28 for v in blocks.values())
  selection=np.array([blocks[k] for k in order])
  rows=[];symbols=[]
  fix=0
  for line in stream:
   if line.strip()==b'FRG1':
    fix+=1
    nxt=next(stream)
    assert nxt.startswith(b'\tchr4;')
    line=b'FRG1'+nxt
   gene,_,_,_,_,_,vals=line.split(b'\t',6)
   if vals.translate(None,b'0123456789\t\r\n') or b'\t\t' in vals:raise ValueError('Count format')
   v=np.fromstring(vals,sep='\t',dtype=np.int64)
   assert v.size==len(cols)
   symbols.append(gene.decode())
   rows.append(v[selection].sum(1))
  assert fix==1 and len(rows)==33121
 return np.array(rows).T,np.array(symbols,dtype='U')


def read193309(meta,counts):
 """One pair per person, preferentially from a common anatomical region."""
 sites=collections.defaultdict(lambda:collections.defaultdict(list))
 titles=set()
 for z in meta.read_text(encoding='utf8').split('^SAMPLE = ')[1:]:
  title=re.search('!Sample_title = (.*)',z)[1]
  assert title not in titles
  titles.add(title)
  d=dict(re.findall('!Sample_characteristics_ch1 = ([^:]+): (.*)',z))
  if d['visit_id']!='01' or not d['subject_id'].startswith('AD_'):continue
  key=d['subject_id']
  site=d['skin type']
  area=d['anatomic_region']
  assert area in ['arm','wrist','hand','back_of_knee','feet']
  assert site in ['LS','NL'] and title.startswith(f'01_{key}_{site}_')
  sites[key][site].append((title,area))
 pairs=[]
 for key in sorted(sites):
  ls,nl=sites[key]['LS'],sites[key]['NL']
  if ls and nl:pairs.append(min((la!=na,l,n) for l,la in ls for n,na in nl))
 assert len(pairs)==27 and sum(k[0] for k in pairs)==3
 order=[r[j] for j in (1,2) for r in pairs]
 with gzip.open(counts,'rt',encoding='utf8',newline='') as stream:
  data=csv.reader(stream)
  head=next(data)
  assert head[0]=='gene_name' and set(head[1:])==titles and len(head)==340
  idx=[head.index(t) for t in order]
  names=[];rows=[]
  for r in data:
   assert len(r)==len(head) and all(r[j].isdigit() for j in idx)
   names.append(r[0])
   rows.append([int(r[j]) for j in idx])
 return np.array(rows).T,np.array(names,dtype='U')

def main():
 if not __debug__:raise RuntimeError('Run with assertions enabled')
 with (root/'sources55.csv').open() as stream:files=list(csv.DictReader(stream))
 for e,n,reader in [('193309',27,read193309),('330551',19,read330551)]:
  if sys.argv[1:] and e not in sys.argv[1:]:continue
  args={r['type']:acquire(r) for r in files if r['study']==e}
  z,names=reader(args['samples'],args['counts'])
  d=len(names)
  assert z.shape==(2*n,d) and np.all(z>=0) and np.all(z<2**31) and (z.sum(1)>0).all()
  assert len(set(hashlib.sha256(t.astype('<i4').tobytes()).digest() for t in z))==2*n
  np.ascontiguousarray(z,dtype='<i4').tofile(out/(e+'.bin'))
  np.save(out/(e+'.npy'),names)
  (out/(e+'.cfg')).write_bytes(f'{e} 1 {n} {d} {d} 1\n'.encode())
  expected=(root/'expected55.sha256').read_text().splitlines()
  for row in expected:
   digest,rel=row.split('  ')
   if rel.startswith(e+'.'):assert sha(out/rel)==digest,rel
  print(e,z.shape,len(set(names)),flush=True)
if __name__=='__main__':main()
