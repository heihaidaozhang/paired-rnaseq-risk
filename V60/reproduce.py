"""Offline numerical replay from rights-cleared summaries. No patient downloads."""
import os,subprocess,hashlib,sys
from pathlib import Path as P
os.chdir(P(__file__).resolve().parent)
if not __debug__:raise RuntimeError('Keep Python assertions enabled')
os.environ.update(OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONUTF8='1')
def run(*args):
    subprocess.run([sys.executable,'-B',*args],check=True)
def sha(f):return hashlib.sha256(P(f).read_bytes()).hexdigest()
def verify():
    for line in P('manifest.sha256').read_text(encoding='utf8').splitlines():
        h,f=line.split('  ',1)
        assert sha(f)==h,f
    print('Manifest verified',flush=True)
    run('comparisons.py','data','rebuilt')
    run('areas.py','rebuilt')
    run('theory/audit60.py','--input','data','--out','expected')
    for study in ['197056','268958']:
        run('theory/check_replay.py','replay/'+study)
        run('verdict.py','replay/'+study,'rebuilt')
    for m in ['transport','portfolio']:
        run('theory/'+m+'.py','--input','data/V59/expected','--out','rebuilt/'+m+'.csv')
    run('theory/verify60.py')
    # A platform may use another optimum in a degenerate linear program.
    import pandas as pd,numpy as np
    for f in P('expected').glob('*.csv'):
        if f.name=='partition.csv':continue
        a,b=[pd.read_csv(p,keep_default_na=False) for p in [f,P('rebuilt')/f.name]]
        assert a.shape==b.shape and list(a)==list(b),f
        for k in a:
            if a[k].dtype.kind in 'fi':assert np.allclose(a[k],b[k],rtol=1e-8,atol=1e-10), (f,k)
            else:assert a[k].equals(b[k]),(f,k)
    run('figures.py','expected','data/V59/expected')
    print('Offline checks passed. The Brier components themselves require partition.py and V59 fits.')
if __name__=='__main__':verify()
