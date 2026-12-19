"""Run in a fresh copy of the V51 archive. Offline by default."""
import argparse,os,sys,subprocess,hashlib,shutil
from pathlib import Path as P
if not __debug__:raise RuntimeError('Python assertions must be enabled')
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONUTF8='1',LC_ALL='en_US.UTF-8',LANG='en_US.UTF-8')
def run(s,*args):
    subprocess.run(['Rscript' if s.endswith('.R') else sys.executable,s,*map(str,args)],check=True)
def checked(path):
    for s in P(path).read_text(encoding='utf8').splitlines():
        h,p=s.split('  ',1)
        assert hashlib.sha256(P(p).read_bytes()).hexdigest()==h,p
def compare(x,y):
    import pandas as pd
    pd.testing.assert_frame_equal(pd.read_csv(x),pd.read_csv(y),check_dtype=False,atol=1e-9,rtol=1e-8)
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--workers',type=int,default=2,choices=range(1,9))
    ap.add_argument('--sim',action='store_true')
    ap.add_argument('--r',action='store_true')
    ap.add_argument('--prior',nargs=2,type=P,help='full-run directories for Additional files 3 and 4')
    ap.add_argument('--external',action='store_true',help='download and rebuild the two new series only')
    args=ap.parse_args()
    checked('manifest.sha256')
    if args.external or args.prior:
        for d in ['fit','ext','geo','raw_cache_backup','study51.lock']:
            if P(d).exists():raise RuntimeError('Use a fresh extraction for rebuilding')
        for d in ['ext','logs','fit','geo','results']:P(d).mkdir(exist_ok=True)
        if args.prior:
            x,y=(p.resolve() for p in args.prior)
            assert (x/'fit/154200_1q.ok').exists() and (y/'fit/181143_1q.ok').exists()
            os.environ.update(BASE49=str(x),BASE50=str(y))
            if (x/'lib').is_dir() and not P('lib').exists():shutil.copytree(x/'lib','lib')
            shutil.copy2(x/'geo/gene.gz','geo/gene.gz')
            P('cache').rename('raw_cache_backup')
            P('cache').mkdir()
            run('jobs51.py','init')
            checked('reference/study51.lock')
            run('jobs51.py','full',args.workers)
            from fetch51 import download
            for e in ['93326','150961']:download(e)
            run('external51.py','rebuild')
        else:
            from fetch51 import download
            from external51 import new,prep,setup_ds
            for e in new:download(e);prep(e);setup_ds(e)
            for row in P('new51.lock').read_text().splitlines():
                h,p=row.split('  ',1)
                if p.startswith('ext/pilot') and not any(e in p for e in new):continue
                assert hashlib.sha256(P(p).read_bytes()).hexdigest()==h,p
        run('jobs51.py','test',args.workers,'both','93326','150961')
        ds=['154200','96783','181143'] if args.prior else []
        run('jobs51.py','pilot',1,'ds',*ds,'93326','150961')
        if args.prior:
            run('extract51.py')
            run('replace51.py',args.workers)
            for p in P('raw_cache_backup').glob('*.csv'):compare('cache/'+p.name,p)
        else:
            import pandas as pd
            from extract51 import collect
            control=pd.read_csv('cache/study.csv')
            for e in new:
                a,_=collect('test',e)
                x=pd.DataFrame(a);x.study=x.study.astype(int)
                y=control.loc[control.study==int(e),x.columns].reset_index(drop=True)
                pd.testing.assert_frame_equal(x,y,check_dtype=False,atol=1e-9,rtol=1e-8)
            print('PASS new series raw rebuild')
    for s in ['mechanism51.py','verify51.py','budget51.py','common51.py','score51.py','leverage51.py','sensitivity51.py','fig51.py']:run(s)
    if args.r or args.prior:run('compare51.R')
    if args.sim or args.prior:run('stress51.py')
    n=0
    for p in sorted(P('expected').glob('*.csv')):
        if p.name=='coverage51.csv' and not (args.sim or args.prior):continue
        compare(P('results')/p.name,p);n+=1
    print('PASS',n,'tables. Simulation',('included' if args.sim or args.prior else 'skipped. Use --sim to repeat.'))
if __name__=='__main__':main()



