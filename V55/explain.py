"""Post-lock diagnostic of the projection identity. No model selection."""
import pandas as pd,numpy as np
from pathlib import Path as P
def decompose(p,q,y):
    m=q.mean(-1);r=p.mean(-1);t=y.mean(-1)[:,None]
    # Recover shift from interior coordinates. Requires at least one per pilot.
    mid=(q>0)&(q<1);assert mid.any(-1).all()
    c=((q-p)*mid).sum(-1)/mid.sum(-1)
    a=(p+c[...,None]).clip(0,1)
    assert np.max(abs(a-q))<1e-11
    y=y[:,None,:]
    res=p+c[...,None]-q
    boundary=2*(res*(q-y)).mean(-1)
    cost=((p-q)**2).mean(-1)
    raw=cost-2*c*(m-t)
    assert boundary.min()>-1e-10
    gain=((p-y)**2-(q-y)**2).mean(-1)
    assert np.max(abs(raw+boundary-gain))<1e-10
    pure=(r-t)**2-(m-t)**2
    return dict(before=r,after=m,truth=t,shift=c,clipped=(~mid).mean(-1),bound=raw,boundary=boundary,brier_gain=gain,mae_gain=abs(r-t)-abs(m-t),mean_component=pure,centered_component=gain-pure,certified=((raw>1e-10)&(abs(m-t)<abs(r-t)-1e-10)),past_target=(c*(t-m)>=0))
if __name__=='__main__':
    rows=[]
    for e in pd.read_csv('plan/cohorts.csv',dtype=str).study:
        x=np.load(f'work/forecasts{e}.npz')['Main']
        q=np.load(f'work/forecastsA{e}.npz')['Projected']
        y=np.load(f'work/events{e}.npz')['y'].astype(float)
        d=decompose(x,q,y)
        for n in [1,24]:
            rows.append(dict(study=e,draws=n,**{k:v[:n].mean() for k,v in d.items()}))
    out=pd.DataFrame(rows)
    out.to_csv('results/mechanism.csv',index=False,float_format='%.12g',lineterminator='\n')
    print(out[['study','draws','before','after','truth','clipped','brier_gain','mae_gain','mean_component','centered_component']].round(5).to_string(index=False))
