"""Recompute decisions, contrasts and summary identity checks without participant data."""
import sys,subprocess
from pathlib import Path
import pandas as pd,numpy as np
if not __debug__:raise RuntimeError('Keep Python assertions enabled.')
root=Path(sys.argv[1] if len(sys.argv)>1 else 'results')
subprocess.run([sys.executable,'-B','audit/decision_replay.py',str(root)],check=True)
def read(n):return pd.read_csv(root/(n+'.csv'))
c=read('choices')
assert not c.duplicated(['study','assignment','endpoint','loss','rule']).any()
p=read('proxies')
assert len(p)==488 and (p.original==p.protocol).all()
m=c.query('assignment<=12').groupby(['study','endpoint','loss','rule']).agg(regret=('regret','mean'),value=('value','mean'),miss=('wrong','sum'))
h=read('policies').query('scope=="mean"').set_index(m.index.names).sort_index()
assert np.allclose(m,h[['regret','loss_mean','miss']],atol=1e-10,rtol=0)
z=read('gain')
assert np.max(np.abs(z.gain-z.gross+z.harm))<1e-10
a=read('gate')
assert np.max(np.abs(a.gain_never-a.uniform_random-a.equal_cost_gain))<1e-10
g=read('sign_budget')
assert np.max(abs(np.minimum(g.g,-g.h)-g.advantage))<1e-10
r=read('residual_scores')
w=read('residual_choices')
assert len(r)==12*2*3*4*11 and len(w)==12*2*3*2*9
for l in ['mae','brier']:
    u=r.query('role=="full" and model in ["GeneCal","MainCal"]').pivot(index=['assignment','source','endpoint'],columns='model',values=l)
    v=w[w.loss==l].join(u,on=u.index.names)
    assert np.max(abs(np.where(v.main,v.MainCal,v.GeneCal)-v.value))<1e-10
    assert np.max(abs(v.value-v.regret-np.minimum(v.GeneCal,v.MainCal)))<1e-10
    x=r.query('role=="aux" and source=="PSORT-R" and model in ["GeneCal","MainCal"]').pivot(index=['assignment','source','endpoint'],columns='model',values=l)
    j=w.query('loss==@l and rule=="guide6"').join(x,on=x.index.names)
    assert len(j)==36 and np.array_equal((j.MainCal-j.GeneCal< -1e-10).astype(int),j.main)
print('Aggregate replay passed:',len(c),'primary-design and',len(w),'residual decisions')
