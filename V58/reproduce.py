"""Reproduction from pinned releases and public count sources. See README.md."""
import os,sys,hashlib,subprocess,csv,zipfile,urllib.request,shutil,json
from pathlib import Path as P
os.chdir(P(__file__).resolve().parent)
if not __debug__:raise RuntimeError('Assertions required')
os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONUTF8='1')
if os.name=='nt':os.environ.update(LANG='en_US.UTF-8',LC_ALL='en_US.UTF-8')
import numpy as np,pandas as pd
def sha(p):return hashlib.sha256(P(p).read_bytes()).hexdigest()
def run(*args,cwd='.'):
    print('RUN',*args,flush=True)
    subprocess.run([sys.executable,'-B',*args],cwd=cwd,check=True)
v=P('upstream/V57').resolve()
def prepare():
    v.mkdir(parents=True,exist_ok=True)
    z=v.parent/'Paired_RNAseq_V57.zip'
    if not z.exists():
        url='https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v57.0.0/V57-downloads/Paired_RNAseq_V57.zip'
        with urllib.request.urlopen(url,timeout=180) as f:z.write_bytes(f.read())
    assert sha(z)=='68f67ec6bf49ef10334573f3f52c7fa8adb516301b990aa55dabde309a313df4'
    with zipfile.ZipFile(z) as h:h.extractall(v)
    run('reproduce.py','prepare',cwd=v)
    v55=v/'upstream/V55'
    os.environ['ARCHIVE']=str(v/'upstream/Paired_RNAseq_V52.zip')
    run('code/base.py',cwd=v55)
    run('psoriasis/prepare.py',*pd.read_csv('external/inputs.csv',dtype=str).study.tolist())
def historic():
    lib=P('lib').resolve()
    if lib.is_dir() and not (v/'lib').exists():shutil.copytree(lib,v/'lib')
    run('-c',"import reproduce as r;r.settings();r.run('design.py','fit');r.run('external.py','fit')",cwd=v)
def compare():
    for path in P('expected').rglob('*.csv'):
        dest=path.relative_to('expected')

        pd.testing.assert_frame_equal(pd.read_csv(path),pd.read_csv(dest),check_dtype=False,atol=1e-8,rtol=1e-8)
    for baseline,rerun in [('biology/tables','private/biology'),('theory/benchmark','private/benchmark')]:
        for f in P(baseline).glob('*.csv'):
            pd.testing.assert_frame_equal(pd.read_csv(f),pd.read_csv(P(rerun)/f.name),check_dtype=False,rtol=1e-8,atol=1e-8)
    print('Numerical comparison passed')
def check():
    for row in P('manifest.sha256').read_text().splitlines():
        h,f=row.split('  ',1);assert sha(f)==h,f
    for arm in ['results','additional']:
        q=P('expected')/arm
        t=pd.read_csv(q/'scores.csv')
        a=t.query('endpoint=="QL" and role in ["A","B","full"] and model in ["MainCal","GeneCal"]')
        c=pd.read_csv(q/'contrasts.csv').query('endpoint=="QL" and model=="MainCal"').set_index(['study','assignment']).sort_index()
        for col,y in [('brier','db'),('mae','da')]:
            z=a.pivot(index=['study','assignment','role'],columns='model',values=col)
            p=(z.MainCal-z.GeneCal).unstack('role').sort_index()
            assert c.index.equals(p.index)
            for k,h in [(y+'6',(p.A+p.B)/2),(y+'12',p.full),(y+'A',p.A),(y+'B',p.B)]:assert np.max(abs(c[k]-h))<1e-10,k
        assert (c.forward==((c.db6>1e-10)&(c.da6>1e-10)&(c.db12< -1e-10)&(c.da12< -1e-10))).all()
        assert (c.reverse==((c.db6< -1e-10)&(c.da6< -1e-10)&(c.db12>1e-10)&(c.da12>1e-10))).all()
        z=pd.read_csv(q/'information.csv')
        assert (z.max_error<=z.max_bound+1e-10).all() and (z.wrong*z.certified).sum()==0
        print(arm,'study-assignments',len(c),'score rows',len(t))
    run('theory/test_information.py')
    run('figures.py','expected')
    print('Offline audit passed')
def analysis():
    run('jobs.py','fit')
    run('model58.py')
    # Cross-check training before restoring the exact parameters of the lock.
    for name in ('coefficients.json','calibration_cv.csv'):
        f=P('results')/name
        ref=P('expected')/f
        if name.endswith('json'):
            a,b=[json.loads(p.read_text()) for p in [f,ref]]
            assert a.keys()==b.keys()
            for k in a:np.testing.assert_allclose(a[k],b[k],atol=1e-8,rtol=1e-8)
        else:pd.testing.assert_frame_equal(pd.read_csv(f),pd.read_csv(ref),check_dtype=False,atol=1e-8,rtol=1e-8)
        shutil.copyfile(f,P('private')/('refit_'+name))
        shutil.copyfile(ref,f)
    run('evaluate58.py')
    run('extension.py','aux')
    run('extension.py','test')
    run('extension.py','score')
    run('summaries.py')
    run('tissue.py')
    run('audit/primary.py','all','--report','private/audit.json')
    run('biology/analyze.py','--v57',v,'--out','private/biology')
    run('theory/intercepts.py','--v57',v,'--out','private/benchmark')
    compare()
    run('figures.py')
if __name__=='__main__':
    cmd=sys.argv[1]
    if cmd=='full':prepare();historic();analysis()
    else:dict(prepare=prepare,historic=historic,analysis=analysis,compare=compare,check=check)[cmd]()
