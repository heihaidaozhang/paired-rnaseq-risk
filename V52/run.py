"""Rebuild the V52 result tables from an extracted review archive. See README.md."""
from pathlib import Path
import argparse,sys,os,subprocess,hashlib,shutil
HOME=Path(__file__).resolve().parent
os.chdir(HOME)
def run(*a):
    print('+',*a,flush=True)
    subprocess.run(list(a),check=True)
def py(script,*params):
    run(sys.executable,'scripts/'+script+'.py',*params)
def verify():
    file=Path('SHA256SUMS.txt')
    if not file.exists():raise SystemExit('Use a fresh copy of the complete workflow archive.')
    records=file.read_text(encoding='utf-8').splitlines()
    for line in records:
        h,name=line.split('  ',1)
        p=Path(name)
        if p.is_absolute() or '..' in p.parts:raise ValueError(name)
        if not p.exists() or hashlib.sha256(p.read_bytes()).hexdigest()!=h:raise ValueError('Re-extract original file '+name)
    print('Verified',len(records),'files before analysis.',flush=True)
def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('mode',choices=['verify','offline','figures','raw','audit','history'],default='offline',nargs='?')
    cli.add_argument('--workers',type=int,default=2,help='Concurrent R processes for the raw route. Use 1 to 7.')
    cli.add_argument('--input-cache',help='Optional folder containing raw, geo and metadata subdirectories for the raw route.')
    cli.add_argument('--skip-r',action='store_true',help='Skip the R implementation in offline and history modes.')
    cli.add_argument('--tiff',action='store_true',help='Also produce the publication TIFFs in figures mode.')
    args=cli.parse_args()
    if not __debug__ or sys.byteorder!='little' or sys.maxsize<2**32:raise SystemExit('Use 64-bit little-endian Python with assertions enabled.')
    os.environ.update(OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONUTF8='1',LANG='en_US.UTF-8',LC_ALL='en_US.UTF-8')
    if args.mode in ('verify','offline','raw'):
        verify()
        py('environment','--python-only')
        py('locked_files')
        py('design_audit')
    if args.mode=='verify':return
    if args.mode=='history':
        verify()
        py('environment','--python-only')
        Path('checks').mkdir(exist_ok=True)
        py('development_certificate','--output','checks/development_certificate.csv')
        if not args.skip_r:run('Rscript','--vanilla','scripts/development_check.R')
    if args.mode=='offline':
        py('replay')
        if not args.skip_r:run('Rscript','--vanilla','scripts/verify.R')
    if args.mode=='raw':
        if not 1<=args.workers<=7:raise ValueError('--workers')
        if Path('fit').exists() or Path('results').exists():
            raise SystemExit('Start raw mode from a fresh copy. For resumable stages see RUNBOOK.md.')
        py('environment')
        params=['--workers',str(args.workers)]
        if args.input_cache:params+=['--input-cache',args.input_cache]
        py('raw52',*params)
    if args.mode=='audit':
        py('fit_audit')
        run('Rscript','--vanilla','scripts/assay_audit.R')
    if args.mode=='figures':
        if not Path('results/pool_scores.csv').exists():raise SystemExit('Run the offline or raw route before drawing figures.')
        for part in ['design','risk','transfer','shortlist','yield','pools']:
            py('figures_'+part, *(['--tiff'] if args.tiff else []))
    print('PASS',args.mode,flush=True)
if __name__=='__main__':main()