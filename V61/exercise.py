"""Synthetic software checks only."""
from pathlib import Path as P
import numpy as np,pandas as pd,subprocess,sys
if not __debug__:raise RuntimeError('Enable assertions')
ref=P(sys.argv[1]).resolve();out=P(sys.argv[2]).resolve()
out.mkdir(exist_ok=False,parents=True)
app=P(__file__).resolve().parent/'external.py'
f=np.load(ref/'upstream/V57/upstream/V55/base52/payload/frozen_source.npz')
symbols=sorted(set(f['symbol'][f['unique']].tolist()+['IL17A','IL36G','IL17F','CXCL1','CCL20','S100A7'])-{''})
def job(stage,success=True):
    task=subprocess.run([sys.executable,'-B',app,stage,ref,w,str(61000000+n),d],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,errors='replace')
    if success:print(task.stdout,flush=True)
    if (task.returncode==0)!=success:raise RuntimeError(task.stdout[-1500:])
    if not success:assert 'AssertionError' in task.stdout,task.stdout
for n in [24,60]:
    d=out/('in'+str(n));d.mkdir()
    w=out/('test'+str(n))
    r=np.random.default_rng(62000+n)
    pairs=pd.DataFrame(dict(subject=[f'T{i:02d}' for i in range(n)],lesion=[f'L{i}' for i in range(n)],control=[f'C{i}' for i in range(n)]))
    a=r.poisson(r.uniform(12,180,(len(symbols),1))*r.lognormal(0,.4,(len(symbols),2*n)))
    table=pd.DataFrame(a,columns=[*pairs.lesion,*pairs.control])
    table.insert(0,'symbol',symbols)
    table.to_csv(d/'counts.csv',index=False)
    bad=pairs.copy();bad.loc[1,'subject']=bad.loc[0,'subject']
    bad.to_csv(d/'pairs.csv',index=False);job('prepare',False)
    pairs.iloc[::-1].to_csv(d/'pairs.csv',index=False)
    job('prepare')
    original=(d/'pairs.csv').read_bytes()
    pairs.to_csv(d/'pairs.csv',index=False);job('lock',False)
    (d/'pairs.csv').write_bytes(original)
    job('lock')
    p=w/'predictions.csv';buf=p.read_bytes()
    assert len(pd.read_csv(p))==(12+(n==60))*22
    p.write_bytes(buf+b'\n');job('score',False)
    p.write_bytes(buf);job('score')
    x=pd.read_csv(w/'summaries'/f'{61000000+n}_criterion.csv')
    assert x.status.eq('software test').all() and x.extra.eq(int(n==60)).all()
    assert x.stable.isna().eq(n==24).all()
    assert ('guide12' in set(pd.read_csv(w/'scores.csv').role))==(n==60)
    print('Passed synthetic pipeline and 3 rejection checks',n,flush=True)
