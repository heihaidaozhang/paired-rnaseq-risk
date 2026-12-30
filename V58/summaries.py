"""Tabulate prospective selection and descriptive size curves."""
from pathlib import Path as P
import pandas as pd,numpy as np
from jobs import save
def output():
    t=pd.read_csv('additional/scores.csv')
    v=t[t.role.isin(["full","guide6","guide12"])].query('assignment<=12 and endpoint=="QL" and model in ["GeneCal","MainCal"]')
    cv=pd.read_csv('results/calibration_cv.csv').query('m==12').groupby('method')[['brier','mae']].mean()
    out=[]
    for (e,j),g in v.groupby(['study','assignment']):
        assert len(g)==6 and not g.duplicated(["role","model"]).any()
        for loss in ['brier','mae']:
            w=g.pivot(index='role',columns='model',values=loss)
            for rule in ['development','guide6','guide12']:
                x=cv[loss] if rule=='development' else w.loc[rule]
                choice='MainCal' if x.MainCal<x.GeneCal-1e-10 else 'GeneCal'
                regret=w.loc['full',choice]-w.loc['full'].min()
                out.append(dict(study=e,assignment=j,loss=loss,choice=choice,rule=rule,guideGap=x.MainCal-x.GeneCal,
                                targetGap=w.loc['full','MainCal']-w.loc['full','GeneCal'],regret=regret,wrong=int(regret>1e-10)))
    save(out,'additional/guide.csv')
    for arm in ['results','additional']:
        z=pd.read_csv(arm+'/scores.csv')
        q=z.query('assignment<=3 and role in ["A","full","curve"] and endpoint=="QL"')
        assert not q.duplicated(['study','assignment','m','model']).any()
        save(q.groupby(['study','m','model'])[['observed','forecast','brier','mae']].mean().reset_index(),arm+'/curves.csv')
        q=z.query('assignment<=12 and role in ["A","B","full"] and endpoint=="QL"')
        tab=[]
        for (e,m,k),g in q.groupby(['study','m','model']):
            for first in [True,False]:
                if not first and g.assignment.max()==1:continue
                s=g[g.assignment==1] if first else g
                tab.append(dict(study=e,m=m,model=k,scope='first' if first else 'repeat',draws=s.assignment.nunique(),
                    **{c:s[c].mean() for c in ['brier','mae','observed','forecast','bias']}))
        save(tab,arm+'/benchmarks.csv')
if __name__=='__main__':output()
