"""Independent scores for the exploratory modifier using the secondary audit modules."""
from pathlib import Path as P
import sys,numpy as np,pandas as pd
sys.path.insert(0,str(P('audit').resolve()))
import check57 as ck,external57 as ext
from scipy.special import expit,logit
if not __debug__:raise RuntimeError('Assertions required')
ck.init()
data=pd.read_csv('diagnosis57.csv').set_index(['study','assignment','model'],verify_integrity=True)
assert len(data)==288
worst=0
for e in ck.PREV+list(ext.N):
    old=e in ck.PREV
    C,idx,loc,mask,seq,pred,_=(ck.history if old else ext.case)(e)
    for j,u in enumerate(seq[:12],1):
        fit,_,_,_=pred(u)
        orig=fit['Main']
        # Operation on probabilities alone, using the fitted offset, without changing any inputs.
        alt=expit(logit(orig)-(1 if e in ('197056','268958') else -1)*ck.B['Main'][3])
        path=(P('private') if old else ext.B)/f'{e}_{j}.bin'
        z,_=ck.fitted(C,u[-12:],mask,path)
        y=dict(ck.events(z,loc,idx))['QL']
        for k,q in [('original',orig),('neutral',alt)]:
            row=data.loc[int(e),j,k]
            diff=ck.loss(q,y)-ck.loss(fit['Gene'],y)
            half=diff[:2].mean(0);full=diff[2]
            gap=q.mean()-fit['Gene'].mean()
            worst=max(worst,np.max(abs(row[['gap','da6','db6','da12','db12']].values-np.r_[gap,half,full])))
            assert row.forward==(min(half)>1e-10 and max(full)<-1e-10)
            assert row.opposite==(max(half)<-1e-10 and min(full)>1e-10)
            assert row.higher_gains==(gap*(full[1]-half[1]) < -1e-10)
assert worst < 1e-10
print('PASS post hoc checks',len(data),worst)
