"""Identification region for the rate if unmapped list entries had unknown binary labels.
Post hoc sensitivity only. Keep every mapped outcome and its native adjustment fixed.
"""
import numpy as np,pandas as pd
from score import persist
from secondary import read,groups
from atopic import ad
def report():
 results=[];summary=[]
 base=pd.read_csv('results/transfer_summary.csv')
 for e,view in groups+[(x,'followup') for x in ad]:
    f,_,ix,t=read(e);G=f.shape[1];m=len(ix);p=f.mean()
    assert 0<m<G==5141
    vals=[]
    for j,z in enumerate(t):
        y=z.mean()
        c=z.sum(axis=1).mean()
        low=c/G;high=(c+G-m)/G
        bmin=p-high;bmax=p-low
        assert abs(low-(m/G)*y)<1e-14 and abs(high-low-(1-m/G))<1e-14
        needed=(p*G-c)/(G-m)
        sign='over' if bmin>1e-14 else ('under' if bmax < -1e-14 else 'ambiguous')
        vals.append(dict(study=int(e[:6]),view=view,draw=j+1,full=G,mapped=m,fullMean=p,mappedRate=y,rateLo=low,rateHi=high,biasLo=bmin,biasHi=bmax,missingTipping=needed,identified=sign))
    results+=vals
    d=pd.DataFrame(vals);a=vals[0].copy();a.pop('draw')
    r=base[(base.study==a['study'])&(base.view==view)].iloc[0]
    assert abs(a['mappedRate']-r.meanY)<1e-14
    a.update(drawsOver=int((d.identified=='over').sum()),drawsUnder=int((d.identified=='under').sum()),
      drawsUnresolved=int((d.identified=='ambiguous').sum()),allDrawsLo=d.biasLo.min(),allDrawsHi=d.biasHi.max())
    summary.append(a)
 v=pd.DataFrame(summary)
 persist(pd.DataFrame(results),'rate_bounds_draws');persist(v,'rate_bounds')
 print(v[['study','view','fullMean','biasLo','biasHi','identified','drawsOver','drawsUnder','drawsUnresolved','allDrawsLo','allDrawsHi']].round(5).to_string(index=False))
if __name__=='__main__':report()
