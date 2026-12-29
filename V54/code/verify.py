from pathlib import Path as P
import numpy as np,pandas as pd,sys,hashlib
from summarize import combine
E=P('expected')
def same(x,y,tol=1e-8):
    pd.testing.assert_frame_equal(x,y,check_dtype=False,check_exact=False,atol=tol,rtol=tol)
same(combine(E),pd.read_csv(E/'aggregate.csv'))
same(pd.read_csv('atg54/atg_results.csv'),pd.read_csv(E/'atg_results.csv'))
f=pd.read_csv(E/'frontier.csv');q=pd.read_csv(E/'partitions.csv')
assert len(q)==1026
for b in range(5):
    a=q[q.bits==b];u=f[f.bits==b]
    assert np.isclose(a.bestMAE.min(),u[u.rule=='minimum'].maxMAE.item())
    assert np.isclose(a.bestExcess.min(),u[u.rule=='free'].avgExcess.item())
if P('record').exists():
    for p in P('record').glob('*.txt'):
        for row in p.read_text().splitlines()[1:]:
            h,name=row.split('  ',1)
            if name.startswith('results/'):name='expected/'+name.split('/')[1]
            if name.startswith(('plan/','code/','expected/')):
                assert hashlib.sha256(P(name).read_bytes()).hexdigest()==h,name
if sys.argv[1]=='full':
    for p in E.glob('*.csv'):
        if p.name.startswith(('atg_','digest','secondaryHash')):continue
        a,b=pd.read_csv(p),pd.read_csv(P('results')/p.name)
        same(a,b,1e-6)
    print('Raw analysis matches reference tables within 1e-6')
print('Verified aggregate scores, partition minima and synthetic channels')
