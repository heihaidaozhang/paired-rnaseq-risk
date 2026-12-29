"""Build a simplex Brier stack without any V54 or V55 evaluation outcomes.
Supply a completed V54 root from python run.py full. No refitting during V55."""
from pathlib import Path as P
import pandas as pd,numpy as np,sys
from scipy.optimize import minimize
names='Frozen History Source Diagnosis Marker Coherence Bit1 Bit2 Gene Main Fusion Ensemble'.split()
def train(r):
    mat=[]
    for e in '244679 283313 306437 137430 141571'.split():
        k=e+'M' if e=='306437' else e
        t=pd.read_csv(r/f'base52/replay/target{k}.tsv.gz',sep='\t')
        y=t.iloc[:,1:].to_numpy().T.reshape(24,-1,len(t))[:,0]
        with np.load(r/f'work/forecasts{e}.npz') as f:
            a=np.array([(f[n]-y[:,None,:]).ravel() for n in names])
        m=a@a.T/a.shape[1]
        check=pd.read_csv(r/f'results/scores{e}.csv').groupby('method').brier.mean().loc[names]
        assert np.allclose(np.diag(m),check,atol=1e-10)
        mat.append(m);del a
    return np.array(mat)
def fit(ms):
    v=len(names);m=ms.mean(0)+np.eye(v)*1e-5
    opt=minimize(lambda w:(w@m@w,2*m@w),np.ones(v)/v,method='SLSQP',jac=True,bounds=[(0.,1.)]*v,constraints={'type':'eq','fun':lambda w:w.sum()-1},options={'ftol':1e-14,'maxiter':500})
    assert opt.success and abs(opt.x.sum()-1)<1.e-8
    w=opt.x.copy();w[w<1e-8]=0;w/=w.sum()
    assert w@m@w-min(m@w)<1e-7
    return w
if __name__=='__main__':
    m=train(P(sys.argv[1]))
    w=fit(m)
    if '--freeze' in sys.argv:
        assert not P('plan/weights.csv').exists()
        pd.DataFrame(dict(method=names,weight=w)).to_csv('plan/weights.csv',index=False,lineterminator='\n')
        pd.DataFrame(m.reshape(-1,len(w)),columns=names).to_csv('plan/gram.csv',index=False,lineterminator='\n')
    assert np.allclose(w,pd.read_csv('plan/weights.csv').weight,atol=1e-6)
    print(dict(zip(names,w)))
