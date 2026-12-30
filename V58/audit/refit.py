"""Rerun both external primary fits with separate outputs and compare every array."""
from pathlib import Path as P
import sys
sys.path.insert(0,str(P(__file__).resolve().parents[1]))
from extension import work
import numpy as np,pandas as pd,subprocess
dest=P('private/refit');dest.mkdir(exist_ok=True,parents=True)
studies=pd.read_csv('external/inputs.csv',dtype=str).study.tolist()
roles,jobs=work(studies)
for e in studies:
    ids=[r['target'] for r in roles if r['assignment']==1 and r['role'] in ['A','B','full'] and r['study']==e]
    assert len(ids)==3
    d=[dict(jobs[k],out=(dest/(k+'.bin')).as_posix()) for k in ids]
    f=dest/(e+'.tsv')
    pd.DataFrame(d).to_csv(f,index=False,sep='\t')
    subprocess.run(['Rscript','--vanilla','extended.R',str(f)],check=True)
    for k,r in zip(ids,d):
        x,y=[np.fromfile(p) for p in [r['out'],jobs[k]['out']]]
        assert len(x)==len(y)>0
        np.testing.assert_allclose(x,y,atol=1e-10,rtol=1e-10)
        print(e,k,'maximum difference',abs(x-y).max(),flush=True)
