"""Preflight for a new study. Eligibility must also be checked against source documents."""
import csv,sys,subprocess,hashlib,json,os
from pathlib import Path as P
if not __debug__:raise RuntimeError('Enable Python assertions')
def digest(f):return hashlib.sha256(f.read_bytes()).hexdigest()
if len(sys.argv)!=6:raise SystemExit('external.py prepare|lock|score V59 WORK ID CSV_DIRECTORY')
act,ref,folder,sid,source=sys.argv[1:]
assert sid.isdecimal() and int(sid)>0 and sid==sid.strip()
ref=P(ref).resolve();folder=P(folder).resolve();s=P(source).resolve()
root=P(__file__).resolve().parent
a=ref/'upstream/V57/upstream/V55'
assert digest(a/'base52/payload/frozen_source.npz')=='bc1d6365a1bd577a7b7285015933cd87a42398dae67efda39e2b115de32d5bc3'
assert digest(a/'results/parameters.csv')=='86c9e902e89db73c8b0a65db2740aae831a2cb97de90cf00c47c47b9dfd61724'
assert sid not in set('177040 137143 193677 141221 116006 65832 121212 157194 330551 193309 151243 155176 311770 277961 67785 54456 63979 63980 77314 138485 144269 156451 308055 249027 213761 147704 300278'.split())
assert sid not in {'197056','268958','132195','154200','145091','145092','287022','14509'}
for f in ('pairs.csv','counts.csv'):
    with (s/f).open(encoding='utf-8-sig',newline='') as h:
        r=csv.reader(h);cols=next(r)
        assert len(set(cols))==len(cols) and all(x and x.strip()==x for x in cols)
        if f=='pairs.csv':
            assert cols==['subject','lesion','control']
            rows=list(r)
            assert all(len(x)==3 and all(y and y==y.strip() for y in x) for x in rows)
            assert len(set(x[0] for x in rows))==len(rows)
            assert len(rows)>=24,'At least 24 pairs. For 24 to 29 only the reduced exploratory check is available.'
            assert len(set(x for row in rows for x in row[1:]))==2*len(rows)
        else:
            assert cols[0]=='symbol' and set(cols[1:])==set(x for row in rows for x in row[1:])
            assert all(len(row)==len(cols) for row in r)
if act!='prepare':
    assert json.loads((folder/'source.json').read_text())=={f:digest(s/f) for f in ['pairs.csv','counts.csv']}
os.environ.pop('PINNED_V57',None)
subprocess.run([sys.executable,'-B',root/'trial.py',act,ref,folder,sid,'--csv',s],check=True)
if act=='score':subprocess.run([sys.executable,'-B',root/'verdict.py',folder,folder/'summaries'],check=True)
