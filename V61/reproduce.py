"""Regenerate from aggregate scores. No downloads."""
import csv, hashlib, os, subprocess, sys
from pathlib import Path as P
if not __debug__:raise RuntimeError("Enable Python assertions.")
os.chdir(P(__file__).resolve().parent)
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
for line in P('manifest.sha256').read_text(encoding='ascii').splitlines():
    h,n=line.split('  ',1)
    assert sha(P(n))==h,n
for row in csv.DictReader(P('CC0_TABLES.csv').open(encoding='utf8')):
    if row['repository_path'] in ['V59/expected/scores.csv','V59/expected/residual_scores.csv']:
        assert sha(P('data')/P(row['repository_path']).name)==row['sha256']
def run(*a):
    subprocess.run([sys.executable,'-B',*a],check=True,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1'))
run('allocation.py','data','generated')
run('independent.py','data','generated')
if P('expected').is_dir():
    import pandas as pd
    run('allocation.py','data','expected','--verify')
    for file in ['allocations.csv','coupling.csv','variance.csv']:
        pd.testing.assert_frame_equal(pd.read_csv(P('expected')/file),pd.read_csv(P('generated')/file),check_exact=False,rtol=1e-9,atol=1e-11)
run('figure.py','generated','generated/Figure5.pdf')
print('PASS offline regeneration. No new patient validation.')

