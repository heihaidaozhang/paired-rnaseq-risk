"""Study-level marker summaries across all eligible paired participants. Descriptive only."""
import numpy as np
from pathlib import Path
from collections import Counter
import sys,os,csv
base=Path(sys.argv[1]).resolve()
os.chdir(Path(__file__).resolve().parent)
dest=Path('tables')
dest.mkdir(exist_ok=True)
F=np.load(base/'base52/payload/frozen_source.npz')
programs={'pigment':'TYRP1 PMEL DCT TYR MLANA','epidermal':'IL36G DEFB4A S100A7 S100A8 S100A9 PI3'}
res=[]
coverage=[]
for e in ['330551','193309','151243','155176','311770']:
    n,d=map(int,(base/f'ext/{e}.cfg').read_text().split()[2:4])
    counts=np.fromfile(base/f'ext/{e}.bin',dtype='<i4').reshape(2*n,d)
    depth=counts.sum(1)
    labels=np.load(base/f'geo54/inputs/{e}.npy').tolist()
    rng=np.random.default_rng(560000+int(e))
    ix=rng.integers(0,n,size=(10000,n))
    for program,words in programs.items():
        names=words.split()
        assert all(labels.count(g)==1 for g in names)
        which=[labels.index(g) for g in names]
        if program=='pigment':
            assert not np.isin(which,np.loadtxt(base/f'exclude{e}.txt',dtype=int)-1).any()
            native=np.stack([np.fromfile(base/f'fit/validation{e}_d{j}Y_q.bin',dtype='<f8').reshape(3,-1)[:,which] for j in range(24)])
            for a,g in enumerate(names):
                panel=(F['symbol']==g)&F['unique']
                sign=int(F['sg'][panel].item()) if panel.any() else 0
                q=native[:,0,a]
                effect=native[:,1,a]
                coverage.append(dict(study=e,gene=g,source_direction=sign,first_q=q[0],first_logFC=effect[0],draws_lower=int(((q<=.05)&(effect<0)).sum()),draws_higher=int(((q<=.05)&(effect>0)).sum())))
        vals=np.log2(counts[:,which]*1e6/depth[:,None]+.5)
        diff=(vals[:n]-vals[n:]).mean(1)
        hk='RPLP0 RPL13A RPS18 PPIA TBP HPRT1 GUSB YWHAZ'.split()
        assert all(labels.count(g)==1 for g in hk)
        ref=np.median(np.log2(counts[:,[labels.index(g) for g in hk]]*1e6/depth[:,None]+.5),axis=1)
        anchored=diff-(ref[:n]-ref[n:])
        loo=[np.delete(vals[:n]-vals[n:],j,axis=1).mean() for j in range(len(names))]
        boot=diff[ix].mean(1)
        lo,hi=np.percentile(boot,[2.5,97.5])
        row=dict(study=e,pairs=n,program=program,genes=len(names),in_source=int(np.isin(F['symbol'][F['unique']],names).sum()),control=vals[n:].mean(),lesion=vals[:n].mean(),mean=diff.mean(),median=np.median(diff),negative=int((diff<0).sum()),positive=int((diff>0).sum()),lo=lo,hi=hi,reference_mean=anchored.mean(),loo_min=min(loo),loo_max=max(loo))
        res.append(row)
with (dest/'pigmentation.csv').open('w',newline='',encoding='utf8') as f:
    w=csv.DictWriter(f,list(coverage[0]),lineterminator='\n')
    w.writeheader()
    for r in coverage:w.writerow({k:(f'{v:.10g}' if isinstance(v,float) else v) for k,v in r.items()})
with (dest/'markers.csv').open('w',newline='',encoding='utf8') as f:
    w=csv.DictWriter(f,list(res[0]),lineterminator='\n')
    w.writeheader()
    for r in res:w.writerow({k:(f'{v:.10g}' if isinstance(v,float) else v) for k,v in r.items()})
