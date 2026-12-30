"""V56 clean-room runner. Work in a fresh extraction. No pre-existing fit directory needed."""
from pathlib import Path as P
import hashlib,os,subprocess,sys,shutil,urllib.request,zipfile
import pandas as pd,numpy as np
if not __debug__:raise RuntimeError('Assertions required')
root=P(__file__).resolve().parent
os.chdir(root)
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
if os.name=='nt':os.environ.update(LANG='en_US.UTF-8',LC_ALL='en_US.UTF-8')
def call(*a,wd=root):
    print('RUN',*a,flush=True)
    subprocess.run([sys.executable,*a],cwd=wd,check=True)
def sha(p):return hashlib.sha256(P(p).read_bytes()).hexdigest()
def upstream():
    if os.getenv('V55'):v=P(os.environ['V55']).resolve()
    else:
        v=root/'upstream';v.mkdir(exist_ok=True)
        z=v/'Paired_RNAseq_V55.zip'
        if not z.exists():urllib.request.urlretrieve('https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v55.0.0/V55-downloads/'+z.name,z)
        assert sha(z)=='e28c558becfbccdec391a382cbb6999006bc1e1ee19126a4078c59b2b3cf0793'
        with zipfile.ZipFile(z) as f:f.extractall(v)
        if P('lib').exists():shutil.copytree('lib',v/'lib',dirs_exist_ok=True)
        call('run.py','full',wd=v)
    assert (v/'work/events311770.npz').exists()
    os.environ['V55']=str(v)
    if (v/'lib').exists() and not P('lib').exists():shutil.copytree(v/'lib','lib')
    return v
def compare():
    for p in sorted(P('expected').glob('*.csv')):
        q=P('results')/p.name
        if sha(p)!=sha(q):
            pd.testing.assert_frame_equal(pd.read_csv(p),pd.read_csv(q),check_dtype=False,atol=1e-9,rtol=1e-9)
    print('Compared',len(list(P('expected').glob('*.csv'))),'tables')
def check():
    for line in P('manifest.sha256').read_text().splitlines():
        h,k=line.split('  ',1);assert sha(k)==h,k
    rows=pd.read_csv('expected/summary.csv')
    assert len(rows)==240
    for file in P('expected').glob('scores*.csv'):
        raw=pd.read_csv(file)
        assert len(raw)==24*12
        for draw in [1,24]:
            r=raw[raw.draw<=draw]
            for method,x in r.groupby('method'):
                w=rows[(rows.study==x.study.iloc[0])&(rows.design==x.design.iloc[0])&(rows.method==method)&(rows.draws==draw)]
                assert len(w)==1
                for k in ['brier','mae','auc','ap','lift','p100','observed','expected']:assert np.isclose(w.iloc[0][k],x[k].mean(),atol=1e-8,equal_nan=True)
    call('theory/check_decision.py');call('theory/check_ranks.py')
    call('verify_tables.py',wd=root/'technical')
    print('PASS V56 offline')
def build(mode):
    assert not list(P('fit').glob('*'))
    v=upstream()
    for s in ['prepare','prepare67785','prepare63980','optional/prepare_alt']:call('psoriasis/'+s+'.py')
    call('transport.py','plan')
    assert sha('locks/predictions.sha256')==sha('record/predictions.sha256'),'prediction or input drift'
    call('transport.py','fit');call('transport.py','score');call('alternate.py');call('nested.py');call('complement.py')
    call('analysis56.py','historic')
    if mode=='full':
        for k in ['refit','sensitivity','common','markers']:call(k+'.py',str(v),wd=root/'technical')
        call('verify_tables.py',wd=root/'technical')
    for k in ['historic','new','processing']:call('audit/recompute.py',k)
    call('audit/check_rollups.py');call('audit/check_nested.py')
    compare()
    call('figures.py')
    print('PASS V56',mode)
if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='check':check()
    elif mode=='theory':call('theory/exact_checks.py')
    elif mode in ['full','replicate']:build(mode)
    else:raise ValueError(mode)

