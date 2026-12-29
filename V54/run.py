"""V54. Use a clean extraction for full reconstruction."""
import sys,subprocess,os,hashlib,shutil
from pathlib import Path as P
os.chdir(P(__file__).resolve().parent)
if not __debug__:raise RuntimeError('Use Python with assertions enabled')
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
os.environ.update(LANG='en_US.UTF-8',LC_ALL='en_US.UTF-8',PYTHONUTF8='1',PYTHONUNBUFFERED='1')
def run(*args):
    print('RUN',*args,flush=True);subprocess.run([sys.executable,*args],check=True)
mode=sys.argv[1] if len(sys.argv)==2 else 'check'
if mode not in ['full','check']:raise SystemExit('Use full, or check')
if P('SHA256SUMS.txt').exists():
    for row in P('SHA256SUMS.txt').read_text().splitlines():
        h,k=row.split('  ',1);assert hashlib.sha256(P(k).read_bytes()).hexdigest()==h,k
if mode=='full':
    if list(P('fit').glob('validation*.ok')):raise RuntimeError('Use a fresh working directory for raw analysis')
    run('code/base.py')
    run('geo54/prepare.py')
    run('code/study.py')
    ext=['197056:P','157194:A','268958:P']
    run('code/target.py','lock',*ext)
    run('code/sensitivity.py','lock')
    ids=[x.split(':')[0] for x in ext]+['244679','283313','306437','137430','141571']
    run('code/project.py','create',*ids)
    run('code/target.py','run',*ext)
    run('code/sensitivity.py','run')
    run('code/project.py','score',*ids)
    run('code/frontier.py')
    run('code/summarize.py')
    run('code/dp.py')
    run('code/cost.py')
    run('code/plot.py','results')
    run('atg54/audit/new_audit.py','.')
run('review54/audit_joint.py')
run('review54/audit_binary.py')
run('atg54/atg_check.py')
run('code/verify.py',mode)
print('PASS V54',mode)
