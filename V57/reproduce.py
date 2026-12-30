"""Use a fresh extraction of the V57 ZIP. Keep Python assertions enabled."""
from pathlib import Path as P
import hashlib,sys,os,subprocess,shutil,zipfile,urllib.request,csv
import numpy as np,pandas as pd
here=P(__file__).parent.resolve();os.chdir(here)
if not __debug__:raise RuntimeError('No -O')
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
if os.name=='nt':os.environ.update(LANG='en_US.UTF-8',LC_ALL='en_US.UTF-8',PYTHONUTF8='1')
up=here/'upstream'
pins={52:'6738a03900d9010074dec8dd18bf850bc9027c3af93c6634bf9de020dc43ce0c',54:'a62e5e342c9acd85b6b128ec09393ab2cf7aef3bc2d385291db2cfcc1ecc6560',55:'e28c558becfbccdec391a382cbb6999006bc1e1ee19126a4078c59b2b3cf0793',56:'1af593aed3bc29d50c8b48bdc0cfaff02213610920dbb03193264eb5fbd8d79b'}
def sha(f):return hashlib.sha256(P(f).read_bytes()).hexdigest()
def run(*args):
    print('RUN',*args,flush=True);subprocess.run([sys.executable,'-B',*args],check=True)
def unpack(i):
    file=up/f'Paired_RNAseq_V{i}.zip'
    path=up/('V'+str(i)) if i!=52 else up/'V55/base52'
    if not file.exists():
        url=f'https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v{i}.0.0/V{i}-downloads/'+file.name
        with urllib.request.urlopen(url,timeout=210) as response:data=response.read()
        assert hashlib.sha256(data).hexdigest()==pins[i]
        file.write_bytes(data)
    assert sha(file)==pins[i],file
    with zipfile.ZipFile(file) as z:z.extractall(path)
def settings():
    for i in [54,55,56]:
        os.environ.setdefault('V'+str(i),str(up/f'V{i}'))
def prepare():
    if P('private').exists() and list(P('private').rglob('*.bin')):raise ValueError('Use clean extraction')
    up.mkdir(exist_ok=True)
    for i in [54,55,56,52]:unpack(i)
    for i in [54,55,56]:os.environ['V'+str(i)]=str(up/f'V{i}')
    v=up/'V55';b=v/'base52'
    run(up/'V54/geo54/prepare.py','197056','157194','268958')
    target=v/'geo54/inputs';target.mkdir(exist_ok=True,parents=True)
    for k in ['skin','geo55']:
        run(v/k/'prepare.py')
        for f in (v/k/'inputs').glob('*'):shutil.copyfile(f,target/f.name)
    sys.path.insert(0,str(b/'frozen/v51'))
    from markers43 import markerindex
    os.chdir(b)
    try:
        for f in [*target.glob('*.npy'),*(up/'V54/geo54/inputs').glob('*.npy')]:
            np.savetxt(f.parents[2]/('exclude'+f.stem+'.txt'),np.array(markerindex(np.load(f))[1])+1,fmt='%d')
    finally:os.chdir(here)
    run('frozen_importers/prepare.py')
def check():
    for row in P('manifest.sha256').read_text().splitlines():
        h,p=row.split('  ',1);assert sha(p)==h,p
    for arm,n in [('results',99),('additional',48)]:
        root=P('expected')/arm
        t=pd.read_csv(root/'contrasts.csv');r=pd.read_csv(root/'scores.csv')
        assert len(r)==18*n and len(t)==10*n
        import itertools
        assert r.groupby(['study','assignment','method']).forecast.nunique().max()==1
        x=t[t.endpoint=='QL'].set_index(['study','assignment','method']).sort_index()
        for metric,label in [('brier','db'),('mae','da')]:
            a=r.pivot(index=['study','assignment','role'],columns='method',values=metric)
            z=a.subtract(a.Gene,axis=0).drop(columns='Gene').stack().unstack('role').sort_index()
            assert np.allclose(z.full,x[label+'12'],rtol=0,atol=2e-11)
            assert np.allclose((z.A+z.B)/2,x[label+'6'],rtol=0,atol=2e-11)
        assert abs(t.change-t.rate_term-t.alignment).max()<1e-10
        bnd=pd.read_csv(root/'bounds.csv')
        assert ((bnd.count_forced<=bnd.overlap_forced)&(bnd.overlap_forced<=bnd.reversed)&(bnd.reversed<=bnd.overlap_possible)&(bnd.overlap_possible<=bnd.count_possible)).all()
    run('theory/test_crossing.py')
    run('theory/test_population.py')
    run('theory/test_mean_count.py')
    from compare_panels import compare as panel_check
    import json
    test=panel_check(json.loads(P('example.json').read_text()))
    assert [test[k+'_joint'] for k in ['half','count','overlap']]==['reference','unresolved','candidate']
    print('PASS V57 offline')
def compare():
    for arm in ['results','additional']:
        for ref in (P('expected')/arm).glob('*.csv'):
            pd.testing.assert_frame_equal(pd.read_csv(ref),pd.read_csv(P(arm)/ref.name),check_dtype=False,atol=1e-9,rtol=1e-9)
    print('PASS V57 numerical comparison')
if __name__=='__main__':
    action=sys.argv[1];settings()
    if action=='prepare':prepare()
    elif action=='check':check()
    elif action=='compare':compare()
    elif action in ['fit','full','score']:
        if action=='full':prepare()
        if action!='score':
            run('design.py','fit')
            run('external.py','fit')
        run('evaluate.py');run('external.py','score');compare();run('figures.py')
        for audit in ['inputs57','check57','external57']:run('audit/'+audit+'.py')
    else:raise ValueError(action)
