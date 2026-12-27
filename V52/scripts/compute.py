"""Sequential phases, parallel frozen Rscript workers, fixed roster. No internet calls."""
import os,subprocess,sys,shutil,time,datetime
from pathlib import Path as P
from concurrent.futures import ThreadPoolExecutor
from seal import check,digest,stamp
from pairing import cohorts,targets
def fits(stage,e,w,mode):
 jobfile=P(f'ext/{stage}{e}.txt')
 required=[l.split()[0] for l in jobfile.read_text().splitlines()]
 cfg=P(f'ext/{e}.cfg').read_text().split()
 size=int(cfg[3])*8*(6 if mode=='both' else 3)
 def validate(complete=False):
    done=0
    for t in required:
        p=P(f'fit/{stage}{e}_{t}_{mode}.bin')
        if not p.with_suffix('.ok').exists():
            if complete:raise AssertionError(f'Missing {p}')
            continue
        assert p.stat().st_size==size,p
        done+=1
    return done
 n=validate()
 if n==len(required):return
 print(stamp(),stage,e,n,'/',len(required),'workers',w,flush=True)
 def one(i):
    with open(f'logs/{stage}_{e}_{i}.log','a',encoding='utf8') as out:
        return subprocess.run(['Rscript','refit51.R',stage,str(i),str(w),mode,e],stdout=out,stderr=subprocess.STDOUT).returncode
 with ThreadPoolExecutor(w) as t:codes=list(t.map(one,range(w)))
 if any(codes):
    print('worker failure',codes,flush=True)
    raise RuntimeError('Review worker logs and resume only after addressing cause')
 assert validate(True)==len(required)
 print(stamp(),'assays OK',stage,e,flush=True)
def run(workers,phases,public=False):
 os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',LANG='en_US.UTF-8',LC_ALL='en_US.UTF-8',PYTHONUTF8='1')
 from score import compute,tables
 from transfer import bridge
 if not public:
    from lock52 import verifyInputs
    verifyInputs();check('plan/Analysis.sha256')
 else:check('public_inputs.sha256')
 assert __debug__ and 1<=workers<=8
 for stage in phases:
    assert stage in ['main','bridge','redraw','influ']
    for e in (targets if stage=='bridge' else cohorts):
        w=min(workers,5 if e=='193677' else 7)
        fits(stage,e,w,'both' if stage=='main' else 'q')
        if stage!='bridge':compute(e,stage)
    if stage=='bridge':bridge()
    else:tables(stage)
    print(stamp(),'STAGE COMPLETE',stage,flush=True)
 if not public:check('plan/Analysis.sha256')
 else:check('public_inputs.sha256')
 print(stamp(),'FINISHED',phases)
if __name__=='__main__':
 w=int(sys.argv[1]);run(w,sys.argv[2:] or ['bridge','main','redraw','influ'])
