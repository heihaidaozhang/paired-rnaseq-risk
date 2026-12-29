"""Use a fresh extraction. See README.md for dependencies."""
from pathlib import Path as P
import hashlib,subprocess,sys,os,shutil,zipfile
os.chdir(P(__file__).resolve().parent)
if not __debug__:raise RuntimeError('Assertions must be enabled')
os.environ.update(LANG='en_US.UTF-8',LC_ALL='en_US.UTF-8',PYTHONUTF8='1',PYTHONUNBUFFERED='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
sys.path.insert(0,str(P('code').resolve()))
from base import get,sha,B
def run(*args,cwd='.'):
    print('Run',cwd,*args,flush=True)
    subprocess.run([sys.executable,*args],cwd=cwd,check=True)
def validate(path,d=P('.')):
    for row in P(path).read_text().splitlines():
        h,f=row.split('  ',1)
        assert sha(d/f)==h,f
def build():
    assert not P('locks/all.txt').exists() and not list(P('fit').glob('*.ok'))
    z=P('Paired_RNAseq_V52.zip')
    get(z,'https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v52.0.0/V52-downloads/'+z.name,'6738a03900d9010074dec8dd18bf850bc9027c3af93c6634bf9de020dc43ce0c',os.getenv('ARCHIVE'))
    with zipfile.ZipFile(z) as f:f.extractall(B)
    validate(B/'SHA256SUMS.txt',B)
    validate('record/MANIFEST.txt')
    out=P('geo54/inputs');out.mkdir(parents=True,exist_ok=True)
    for source in ['skin','geo55']:
        run(source+'/prepare.py')
        for f in P(source,'inputs').glob('*'):shutil.copyfile(f,out/f.name)
    validate('record/inputs.sha256',out)
    run('code/v55.py','lock')
    run('code/v55.py','fit')
    run('code/v55.py','score')
    run('code/summary55.py')
    run('compression.py')
    run('explain.py')
def theory():
    run('finite_signal.py',cwd='math')
    run('verify_finite.py')
    run('check.py',cwd='atg')
    run('math/atg_review.py')
if __name__=='__main__':
    how=sys.argv[1] if len(sys.argv)>1 else 'check'
    assert how in ['full','check','theory']
    if P('SHA256SUMS.txt').exists():validate('SHA256SUMS.txt')
    if how=='full':build()
    if how in ['full','theory']:theory()
    run('verify.py',how)
    if how=='full':run('plot55.py','results')
    print('PASS V55',how)
