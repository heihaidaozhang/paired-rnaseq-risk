"""Inventory the complete fit files in a local rebuild and compare reference hashes.
Run after raw52.py. A fingerprint mismatch requires inspection. The diagnostic is
deliberately stricter than numeric replay and may detect a different platform.
"""
from pathlib import Path as P
import hashlib,sys,gzip,csv,re,argparse,json
from collections import Counter
import numpy as np

def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
    for chunk in iter(lambda:f.read(1<<20),b''): h.update(chunk)
 return h.hexdigest()

def inventory(root=P('.'),part='all',partial=False):
 rows=[]
 if part in ['all','base']:
    for f in sorted((root/'ext').glob('*.txt')):
        stage,study=re.fullmatch(r'([a-z]+)(\d+)',f.stem).groups()
        cfg=(root/'ext'/(study+'.cfg')).read_text().split()
        dim=int(cfg[3])
        mode='both' if stage in ['hist','main'] else 'q'
        width=6 if mode=='both' else 3
        for line in f.read_text().splitlines():
            tag,*pairs=line.split()
            b=root/'fit'/(f.stem+'_'+tag+'_'+mode+'.bin');ok=b.with_suffix('.ok')
            if partial and not ok.is_file():continue
            ident,job,size,kept,hits=ok.read_text().split()
            assert (ident,job,int(size))==(study,tag,len(pairs)),ok
            assert 0<=int(hits)<=int(kept)<=dim
            assert b.stat().st_size==8*width*dim,b
            rows.append([stage,study,tag,sha(b),sha(ok)])
    if not partial:assert len(rows)==14223,len(rows)
 if part in ['all','panels']:
    n0=len(rows)
    with (root/'plan/PanelSchedule.csv').open(encoding='utf8') as raw:
        for rec in csv.DictReader(raw):
            batch=rec['batch'];study=rec['study'];start=int(rec['startIndex']);n=int(rec['panels'])
            cache=root/'work/panels/cache'/(batch+'.npz')
            if not cache.exists() and partial:continue
            with np.load(cache) as x:
                bits=x['event'];sign=x['sha']
                assert str(x['study'])==study and int(x['lo'])==start and sign.shape==(n,32)
                assert bits.shape==(n,(4440+7)//8 if study=='283313' else (4590+7)//8)
                assert hashlib.sha256(bits.tobytes()+sign.tobytes()).hexdigest()==str(x['fingerprint'])
                for j in range(n):
                   rows.append(['panels',study,f'Y{start+j:05}',sign[j].tobytes().hex(),hashlib.sha256(bits[j].tobytes()).hexdigest()])
    if not partial:assert len(rows)-n0==19588
 ans={tuple(r[:3]):tuple(r[3:]) for r in rows}
 assert len(ans)==len(rows)
 return ans
def dump(table,path):
 # The last field refers to the auxiliary bytes. In base jobs these are the marker file.
 # In wider-panel jobs they are the packed outcome calls, verified before clean-up.
 with path.open('wb') as g,gzip.GzipFile(filename='',fileobj=g,mode='wb',mtime=0) as f:
    f.write(b'stage\tstudy\tjob\tfitSHA256\tauxiliarySHA256\n')
    for k in sorted(table):f.write(('\t'.join(k+table[k])+'\n').encode('ascii'))
def compare(a,b,output,partial=False):
 if not partial:assert a.keys()==b.keys(),(len(a),len(b),list(set(a)^set(b))[:3])
 ids=sorted(set(a)&set(b))
 if not ids:raise ValueError('No common completed fits')
 counts=Counter(k[:2] for k in ids)
 diff1=Counter(k[:2] for k in ids if a[k][0]!=b[k][0])
 diff2=Counter(k[:2] for k in ids if a[k][1]!=b[k][1])
 with output.open('w',encoding='utf8',newline='') as h:
    w=csv.writer(h,lineterminator='\n')
    w.writerow(['stage','study','completedFits','differentFitSHA256','differentAuxiliarySHA256'])
    for g,n in sorted(counts.items()):w.writerow([*g,n,diff1[g],diff2[g]])
 print('Common fits',len(ids),'fit digest mismatches',sum(diff1.values()),'auxiliary mismatches',sum(diff2.values()),flush=True)
 if diff1 or diff2:raise SystemExit('Inspect discrepancies before interpreting any results.')
if __name__=='__main__':
 args=argparse.ArgumentParser()
 args.add_argument('--stage',choices=['all','base','panels'],default='all')
 args.add_argument('--partial',action='store_true')
 opt=args.parse_args()
 if not __debug__:raise RuntimeError('Run Python with assertions enabled.')
 t=inventory(P('.'),opt.stage,opt.partial)
 with gzip.open('payload/fit_checksums.tsv.gz','rt',encoding='ascii') as f:
    rows=list(csv.reader(f,delimiter='\t'))[1:]
 assert len(rows)==33811
 ref={tuple(r[:3]):tuple(r[3:]) for r in rows if opt.stage=='all' or (opt.stage=='panels')==(r[0]=='panels')}
 P('checks').mkdir(exist_ok=True)
 compare(t,ref,P('checks/hash_comparison.csv'),opt.partial)