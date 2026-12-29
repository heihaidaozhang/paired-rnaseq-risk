"""Study-level analysis of locked predictions. Fractions range from 0 to 1."""
import numpy as np,pandas as pd,sys
from pathlib import Path as P
C=['Gene','Main','Stack']
def aggregate(root):
    ids=pd.read_csv('plan/cohorts.csv',dtype=str).study.tolist()
    rows=[]
    for e in ids:
        for k in ['','A','B']:
            a=pd.read_csv(root/('scores'+k+e+'.csv'),dtype={'study':str})
            assert (a.study==k+e).all()
            a['study']=e
            rows.append(a)
    df=pd.concat(rows,ignore_index=True)
    assert len(df)==len(ids)*24*18 and df.groupby(['study','draw']).method.nunique().eq(18).all()
    assert np.allclose(df.forecast-df.observed,df.bias)
    ix=['study','draw']
    t=df.set_index(ix+['method']).unstack()
    z=pd.DataFrame(index=t.index)
    fields=['observed','forecast','bias','mae','brier','auc']
    for m in ['brier','mae']:
        a=t[m]
        for c in a:
            z[m+'_'+c]=a.Projected-a[c]
        for c in ['Flat','OddsProjected','GeneProjection','CodeSensitivity']:
            assert np.max(abs(t['mae'].Projected-t['mae'][c]))<1e-10
    for c in C:z['win_'+c]=(z['brier_'+c]<-1e-10)&(z['mae_'+c]<-1e-10)
    z['joint']=z[['win_'+c for c in C]].all(axis=1)
    z=z.reset_index()
    metrics=[m+'_'+c for c in C for m in ['brier','mae']]
    limits=z.groupby('study')[metrics].quantile([.1,.9]).reset_index().rename(columns={'level_1':'quantile'})
    u=[];verdict=[]
    d=pd.read_csv('plan/cohorts.csv',dtype=str)
    for n in [1,24]:
        s=df[df.draw<=n].groupby(['study','method'])[fields].mean().reset_index()
        v=z[z.draw<=n].groupby('study')[metrics+['joint']].mean()
        for key,series in [('all',ids),('original',list(d[d.domain=='original'].study)),('transport',list(d[d.domain=='transport'].study))]+[('omit'+e,[k for k in ids if k!=e]) for e in ids]:
            if not series:continue
            ss=s[s.study.isin(series)].groupby('method')[fields].mean().reset_index()
            ss['study']=key
            u.append(ss.assign(draws=n))
            b=v.loc[series]
            passed=(b[metrics]<-1e-10).all(axis=1)
            mac=(b[metrics].mean()<-1e-10).all()
            verdict.append(dict(group=key,draws=n,n=len(b),need=int(np.ceil(2*len(b)/3)),pass_count=sum(passed),macro=mac,majority=int((b.joint>.5).sum()),joint_fraction=b.joint.mean()))
        u.append(s.assign(draws=n))
    return dict(summary=pd.concat(u,ignore_index=True),contrasts=z,variation=limits,decision=pd.DataFrame(verdict))
if __name__=='__main__':
    for k,d in aggregate(P('results')).items():
        d.to_csv('results/'+k+'.csv',index=False,float_format='%.12g',lineterminator='\n')
    print(d.head(3).to_string(index=False))
