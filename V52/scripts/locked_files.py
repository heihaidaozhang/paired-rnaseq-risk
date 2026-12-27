"""Verify the subset of historical seals available in a clean reproduction package.
Source probability data are reconstructed from exact public summary values. No
archive containing the prior submission or individual-level data is distributed.
"""
import csv,io,hashlib,sys,zipfile
from pathlib import Path as P
from collections import Counter
from datetime import datetime
import numpy as np,pandas as pd
from fit_audit import sha
from panel_engine import index

def mparse(f):
 ans={}
 for line in P(f).read_text(encoding='utf8').splitlines():
    h,n=line.split('  ',1)
    assert n not in ans and len(h)==64 and not P(n).is_absolute() and '..' not in P(n).parts
    ans[n]=h
 return ans

def npbytes(save):
 f=io.BytesIO();save(f)
 return hashlib.sha256(f.getvalue()).hexdigest()
def origin(labels):
 t=np.loadtxt('payload/source_list.tsv',dtype='int64',skiprows=1)
 ix=t[:,0]-1;sg=t[:,1].astype('int8')
 names=labels['154200'];cnt=Counter(names)
 mask=np.array([bool(k and cnt[k]==1) for k in names[ix]])
 z=pd.read_csv('replay/origin.tsv.gz',sep='\t',float_precision='round_trip').to_numpy().T
 assert z.shape==(28,5141) and np.isin(z[14:],[0,1]).all() and np.all((z[:14]>=0)&(z[:14]<=1))
 fields=dict(unique=mask,symbol=names[ix].astype('O').astype('U'),p=np.ascontiguousarray(z[:14]),
             sg=sg,y=np.ascontiguousarray(z[14:],dtype='uint8'),ix=ix)
 if P('source/frozen_predictions.npz').is_file():
    with np.load('source/frozen_predictions.npz') as f:
       assert set(f)==set(fields)
       for k,v in fields.items():assert np.array_equal(f[k],v),k
 # ZIP create_system is platform-specific even when every .npy member agrees.
 # Verify the actual original container and all uncompressed bytes independently.
 saved=P('payload/frozen_source.npz')
 with zipfile.ZipFile(saved) as zf:
    assert zf.namelist()==[name+'.npy' for name in fields]
    for name,value in fields.items():
       reconstructed=io.BytesIO()
       np.save(reconstructed,value,allow_pickle=False)
       assert zf.read(name+'.npy')==reconstructed.getvalue(),name
 return sha(saved)

def main():
 assert __debug__ and P('expected/lock_index.csv').is_file()
 items=list(csv.DictReader(P('expected/lock_index.csv').read_text().splitlines()))
 assert len(items)==15 and len(set(t['stage'] for t in items))==len(items)
 clocks=[datetime.fromisoformat(t['time']) for t in items]
 assert clocks==sorted(clocks) and [t['stage'] for t in items[:4]]==['V51','Protocol','Source','Analysis']
 labels=np.load('payload/labels.npz')
 files=mparse('payload/matrices.sha256')
 refs={r['file']:r['sha256'] for r in csv.DictReader(P('payload/sources.csv').read_text().splitlines())}
 inputs={**files,**refs}
 assert len(files)==12 and len(refs)==36
 fixed=origin(labels)
 seen={};coverage=[]
 for t in items:
    m=P('plan')/(t['stage']+'.sha256')
    assert t['manifest']==sha(m),m
    rows=mparse(m);assert len(rows)==int(t['files'])
    tally=Counter()
    for k,v in rows.items():
       if k in seen:assert seen[k]==v,k
       seen[k]=v
       name=P(k)
       if k.startswith('results/'):name=P('expected')/name.name
       if k=='source/frozen_predictions.npz':
          assert v==fixed,(k,v,fixed)
          tally['recreated']+=1
       elif k.startswith('work/symbol'):
          arr=labels[name.stem[6:]]
          assert npbytes(lambda f:np.save(f,arr))==v,k
          tally['recreated']+=1
       elif name.is_file():
          assert sha(name)==v,k
          tally['file']+=1
       elif k in inputs:
          assert inputs[k]==v,k
          tally['inputHashOnly']+=1
       else:
          # Purposive screen, old submission and internal curation records.
          assert k.startswith(('screen/','frozen/','geo/gene.gz','work/pairs','work/columns','work/qc','work/xlsx')),k
          tally['localOnly']+=1
    coverage.append([t['stage'],len(rows)]+[tally[c] for c in ('file','recreated','inputHashOnly','localOnly')])
 assert len(seen)==322
 assert sha('refit51.R')==sha('frozen/v51/refit51.R')
 assert P('plan/PanelSchedule.csv').read_bytes()==index().encode('ascii')
 tag=mparse('payload/tag_v51_manifest.sha256');old=mparse('frozen/v51/manifest.sha256')
 assert len(tag)==len(old)==71 and set(old)==set(tag)
 changed={name for name in old if old[name]!=tag[name]}
 assert changed=={'README.md','fig51.py'}
 for f in ['LICENSE','analysis50.py','budget51.py','extract51.py','jobs51.py','refit51.R','markers43.py','random43.txt']:
    assert tag[f]==sha(P('frozen/v51')/f),f
 P('checks').mkdir(exist_ok=True)
 with open('checks/lock_coverage.csv','w',encoding='utf8',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['record','entries','direct','reconstructed','inputDigestOnly','localRecordOnly'])
    w.writerows(coverage)
 print('Verified all 15 record digests, the exported subset, committed source forecasts and 103 schedules.')
 print('Unshared local files retain their hashes only. See checks/lock_coverage.csv.')
if __name__=='__main__':main()