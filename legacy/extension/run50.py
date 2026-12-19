"""Run in a new extraction of Additional file 4. No network unless --raw."""
from pathlib import Path
import hashlib,argparse,os,sys,subprocess,shutil
if not __debug__:raise RuntimeError("Enable Python assertions")
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONUTF8='1',LANG='en_US.UTF-8',LC_ALL='en_US.UTF-8')
def verify(index):
    for s in Path(index).read_text().splitlines():
        h,p=s.split('  ',1)
        assert hashlib.sha256(Path(p).read_bytes()).hexdigest()==h,p
def call(file,*args):
    exe='Rscript' if file.endswith('.R') else sys.executable
    subprocess.run([exe,file,*map(str,args)],check=True)
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--raw',type=Path,help='Path to the completed full run of Additional file 3')
    ap.add_argument('--workers',type=int,default=2,choices=range(1,9))
    ap.add_argument('--sim',action='store_true',help='Repeat 2400 count simulations')
    ap.add_argument('--r',action='store_true',help='Check the R implementation')
    args=ap.parse_args()
    verify('checksums.txt')
    import pandas as pd
    if args.raw:
        root=args.raw.resolve()
        os.environ['BASE49']=str(root)
        assert (root/'fit/154200_1q.ok').exists(),root
        for d in ['ext','fit','geo','outer.lock','pvalues','archived_cache']:
            assert not Path(d).exists(),'Use a new extraction'
        if (root/'lib').is_dir() and not Path('lib').exists():shutil.copytree(root/'lib','lib')
        Path('cache').rename('archived_cache')
        call('external.py','rebuild')
        call('outer.py',args.workers)
        verify('reference/outer.lock')
        call('external.py',args.workers)
        call('extract.py')
        pd.testing.assert_frame_equal(pd.read_csv('cache/blocks.csv'),pd.read_csv('archived_cache/blocks.csv'),atol=1e-9,rtol=1e-9)
        import external
        chosen=[e for e in external.series+external.new if __import__('numpy').load('cache/indicators'+e+'.npz')['ix'].size]
        call('threshold.R',1,0,*chosen)
        call('dependence.py',*chosen)
        call('influence.py','--build')
    else:call('influence.py')
    for script in ['analysis50.py','details.py','dependence.py','fig50.py']:call(script)
    call('crossed.py',*(['--build'] if args.raw else []))
    if args.r or args.raw:call('compareR.R')
    if args.sim or args.raw:call('nb.py')
    n=0
    for expected in sorted(Path('expected').glob('*.csv')):
        if expected.name=='nb.csv' and not (args.sim or args.raw):continue
        result=Path('results')/expected.name
        pd.testing.assert_frame_equal(pd.read_csv(result),pd.read_csv(expected),atol=1e-9,rtol=1e-8,check_dtype=False)
        n+=1
    print('PASS',n,'derived tables. Count simulation',('checked' if args.sim or args.raw else 'skipped. Use --sim.'))
if __name__=='__main__':main()

