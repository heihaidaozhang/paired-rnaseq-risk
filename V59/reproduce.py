"""Prepare only the inputs used in this evaluation. Python 3.11.4, assertions enabled."""
import sys,os,subprocess,zipfile,hashlib,urllib.request,shutil,csv,time
from pathlib import Path as P
here=P(__file__).resolve().parent
os.chdir(here)
if not __debug__:raise RuntimeError('Keep assertions enabled')
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONUTF8='1')
if os.name=='nt':os.environ.update(LC_ALL='en_US.UTF-8',LANG='en_US.UTF-8')
import pandas as pd,numpy as np
up=here/'upstream'
pins={52:'6738a03900d9010074dec8dd18bf850bc9027c3af93c6634bf9de020dc43ce0c',54:'a62e5e342c9acd85b6b128ec09393ab2cf7aef3bc2d385291db2cfcc1ecc6560',55:'e28c558becfbccdec391a382cbb6999006bc1e1ee19126a4078c59b2b3cf0793',58:'e31a00c6aaf91abc855348f47d2c4c51a299d221421b2c7b3c0c84f7628514bb'}
v55=up/'V57/upstream/V55';v54=v55.parent/'V54';base=v55/'base52';old=up/'V58'
os.environ.update(V55=str(v55),V57=str(up/'V57'))
def sha(p):return hashlib.sha256(P(p).read_bytes()).hexdigest()
def run(*args):
    print('RUN',*args,flush=True)
    subprocess.run([sys.executable,'-B',*args],check=True)
def prepare():
    up.mkdir(exist_ok=True)
    for i,v in [(52,base),(54,v54),(55,v55),(58,old)]:
        f=up/f'Paired_RNAseq_V{i}.zip'
        if not f.exists():
            url=f'https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v{i}.0.0/V{i}-downloads/'+f.name
            for j in range(3):
                try:
                    with urllib.request.urlopen(url,timeout=180) as resp:data=resp.read()
                    assert hashlib.sha256(data).hexdigest()==pins[i]
                    f.write_bytes(data);break
                except Exception:
                    if j==2:raise
                    time.sleep(3)
        assert sha(f)==pins[i],i
        with zipfile.ZipFile(f) as z:z.extractall(v)
    for f in ['coefficients.json','calibration_cv.csv']:assert sha(old/'expected/results'/f)==sha(P('plan')/f)
    run(v54/'geo54/prepare.py','197056','268958')
    sys.path.insert(0,str(base/'frozen/v51'))
    from markers43 import markerindex
    os.chdir(base)
    try:
        for e in ['197056','268958']:
            names=np.load(v54/'geo54/inputs'/(e+'.npy'))
            (v54/('exclude'+e+'.txt')).write_bytes(''.join(f'{i+1}\r\n' for i in markerindex(names)[1]).encode())
    finally:os.chdir(here)
    run(old/'psoriasis/prepare.py','145092','287022')
    run('psoriasis/prepare.py','145091')
    for f in (old/'psoriasis/inputs').glob('*'):
        if f.is_file():shutil.copyfile(f,P('psoriasis/inputs')/f.name)
    residual_input()
    from jobs import inputs
    for k in ['plan','external']:
        for x in csv.DictReader((old/k/'inputs.csv').open()):
            e=x['study']
            if e not in ['197056','268958','145092','287022']:continue
            path,mask=inputs(e)
            assert sha(path/(e+'.bin'))==x['bin'] and sha(mask)==x['mask'],e
def residual_input():
    run('residual/prepare.py','132195')
    for f in P('residual/inputs').glob('*132195*'):shutil.copyfile(f,P('psoriasis/inputs')/f.name)
def fits():
    for step in ['aux','test','historical']:run('run59.py',step)
    for step in ['aux','test']:run('residual59.py',step)
def score():
    run('run59.py','score')
    run('proxy59.py')
    run('residual59.py','score')
    run('biology59.py')
    run('sensitivity.py')
    run('audit/proxy_definition.py')
    run('value59.py')
    run('verify59.py')
def compare():
    paths=sorted(P('expected').glob('*.csv'));assert paths
    for ref in paths:
        pd.testing.assert_frame_equal(pd.read_csv(ref),pd.read_csv(P('results')/ref.name),check_dtype=False,atol=1e-9,rtol=1e-9)
    print('Numerically matched',len(paths),'tables')
def offline():
    for line in P('manifest.sha256').read_text().splitlines():
        h,f=line.split('  ',1);assert sha(f)==h,f
    run('verify59.py','expected')
    run('theory/verify.py')
    run('audit/rational_check.py')
    run('figures.py','expected')
if __name__=='__main__':
    cmd=sys.argv[1]
    if cmd=='full':prepare();fits();score();compare();run('figures.py')
    else:dict(prepare=prepare,fits=fits,score=score,compare=compare,check=offline)[cmd]()
