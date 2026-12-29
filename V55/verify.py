from pathlib import Path as P
import numpy as np,pandas as pd,sys,hashlib
sys.path.insert(0,str(P('code').resolve()))
from summary55 import aggregate
from stack import fit,names
from verify_finite import partitions
a=P('expected')
def equal(p,q):
    pd.testing.assert_frame_equal(pd.read_csv(p),pd.read_csv(q),check_dtype=False,check_exact=False,atol=1e-7,rtol=1e-7)
def manifest(f):
    for row in P(f).read_text().splitlines():
        if '  ' not in row:continue
        h,k=row.split('  ',1)
        if k.startswith('base52/'):continue
        f=P(k)
        if k.startswith('results/') and not f.exists():f=a/f.name
        assert hashlib.sha256(f.read_bytes()).hexdigest()==h,k
manifest('record/MANIFEST.txt')
manifest('record/PREDICTIONS.sha256') if sys.argv[1]!='full' else None
for k,x in aggregate(a).items():pd.testing.assert_frame_equal(pd.read_csv(a/(k+'.csv'),dtype={'study':str}),x,check_dtype=False,check_exact=False,atol=1e-9,rtol=1e-8)
assert np.max(abs(fit(pd.read_csv('plan/gram.csv').values.reshape(5,len(names),len(names)))-pd.read_csv('plan/weights.csv').weight))<1e-6
m=pd.read_csv(a/'mechanism.csv')
assert np.max(abs(m.bound+m.boundary-m.brier_gain))<1e-9
assert (m.boundary>=-1e-10).all()
for rule,g in pd.read_csv(a/'compression.csv').groupby('rule'):
    assert (g.joint.diff().dropna()<=1e-10).all()
    assert g.partitions.sum()==877
    assert np.allclose(g.erasure25.iloc[1:],.25*g.joint.iloc[0]+.75*g.joint.iloc[1:])
if sys.argv[1]=='full':
    if not P('results/mechanism.csv').exists():
        import subprocess
        subprocess.run([sys.executable,'explain.py'],check=True)
    for f in a.glob('*.csv'):
        if f.stem.startswith(('digest','extraHash','secondaryHash')):continue
        equal(f,P('results',f.name))
    print('Full numeric tables reproduced within 1e-7')
print('Summary, paired decision, projection identity, stack and cost checks passed')

