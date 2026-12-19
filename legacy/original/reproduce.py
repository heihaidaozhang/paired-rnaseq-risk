"""Run in a fresh extraction. Original analysis scripts and lockfiles retain their suffixes."""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
os.chdir(ROOT)
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[key] = '1'
os.environ.update(LANG='en_US.UTF-8', LC_ALL='en_US.UTF-8',PYTHONUTF8='1')
import numpy as np
import pandas as pd
import extend48
import design48
from fit48 import sha

def run(*args):
    subprocess.run(args,check=True)

def verify():
    if not __debug__:
        raise RuntimeError('Assertions required. Run without -O')
    for line in Path('checksums.txt').read_text().splitlines():
        digest,name=line.split('  ',1)
        if sha(name)!=digest:
            raise ValueError('Checksum mismatch for '+name)
    print('Code and input checksums verified')

def prepare():
    import get40
    for e in extend48.studies:
        for tag in 'SI':
            get40.get(tag+e)
    run(sys.executable,'download.py',*extend48.studies)
    for e in extend48.studies:
        design48.prepare(e)
    extend48.verify()

def raw(workers):
    if Path('fit').exists():
        raise RuntimeError('Use a fresh extraction for a complete run')
    prepare()
    run(sys.executable,'fit48.py',str(workers))
    run(sys.executable,'extend48.py',str(workers))
    run('Rscript','independent48.R')
    gather()

def gather():
    import gather48
    extend48.verify()
    for e in extend48.studies:
        gather48.collect(e)
    import qc
    qc.summarize()
    for name in Path('cache').glob('*.npz'):
        with np.load(name) as x,np.load(name.name) as y:
            for k in x.files:
                np.testing.assert_allclose(x[k],y[k],rtol=1e-12,atol=1e-14)
    print('Block forecasts, outcomes, packed calls, layouts and list indices verified')

def analyze(full):
    import statistics48,person48,boundary48,exact48,switch48,diagnose,figures
    statistics48.main()
    person48.real()
    boundary48.main()
    exact48.main()
    switch48.run()
    for script in ['coverage48.py','verify_math.py']:
        run(sys.executable,str(ROOT/script))
    diagnose.diagnostics()
    n = fields = 0
    for target in sorted((ROOT/'expected').glob('*.csv')):
        if not full and target.name in ('refit48.csv','validation_qc.csv'):
            continue
        a,b = pd.read_csv(target),pd.read_csv(target.name)
        pd.testing.assert_frame_equal(a,b,check_dtype=False,atol=1e-11,rtol=1e-7)
        n+=1
        fields+=b.size
    assert n==(14 if full else 12)
    figures.render()
    print('PASS',n,'tables and',fields,'cells including labels and missing values')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group()
    group.add_argument('--full',type=int,metavar='WORKERS',help='Redownload data, refit and verify')
    group.add_argument('--prepare',action='store_true',help='Verify submitted count matrices and design only')
    group.add_argument('--from-fits',action='store_true',help='Reanalyze a completed full run with its refit48.csv')
    a=parser.parse_args()
    verify()
    if a.prepare:
        prepare()
        sys.exit()
    if a.full is not None:
        if a.full<1:
            parser.error('Use at least one worker')
        raw(a.full)
    elif a.from_fits:
        gather()
    else:
        Path('replay').mkdir(exist_ok=True)
        for p in Path('cache').glob('*.npz'):
            shutil.copy2(p,'replay')
        os.chdir('replay')
    analyze(a.from_fits or a.full is not None)


