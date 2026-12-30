"""Check production ranking functions on synthetic, often tied data."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import analysis56


def direct(x,y):
    ny=int(y.sum())
    if ny==0:
        return np.nan,0.,0.,np.nan
    d=x[y==1,None]-x[y==0][None,:]
    auc=float((np.mean(d>0)+0.5*np.mean(d==0))) if d.size else np.nan
    vals,groups=np.unique(x[y==1],return_counts=True)
    ap=sum(num*y[x>=cut].mean() for num,cut in zip(groups,vals))/ny
    # Expected number of events under uniform tie breaking, one gene at a time.
    hits=0.
    for cut,num in zip(vals,groups):
        hits+=num*min(1.,max(0.,(100-int((x>cut).sum()))/int((x==cut).sum())))
    return auc,ap,hits/100,hits/100*len(y)/ny


def run():
    rng=np.random.RandomState(622001)
    trials=rows=0
    err=0.
    for n in (100,101,147,320):
        for j in (1,14):
            for k in (0,1,5,23,n//2,n-1,n):
                y=np.array([1]*k+[0]*(n-k))
                rng.shuffle(y)
                for scale in (1,2,13,10000):
                    p=rng.randint(0,scale,size=(j,n))/scale
                    obs=np.array(analysis56.rankmetrics(p,y))
                    exp=np.mean([direct(z,y) for z in p],axis=0)
                    assert np.allclose(obs,exp,equal_nan=True,rtol=0,atol=1e-12)
                    err=max(err,float(np.nanmax(abs(obs-exp))))
                    trials+=1
                    rows+=j
    return dict(analysis_sha256=hashlib.sha256(Path(analysis56.__file__).read_bytes()).hexdigest(),
                panel_tests=trials,ranking_rows=rows,max_error=err)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    print(json.dumps(run(),indent=2))
