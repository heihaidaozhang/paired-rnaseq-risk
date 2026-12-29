"""Audit reported summary and decision tables after check55.py. No study imports."""
import numpy as np
import pandas as pd
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
root=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else here.parent
def read(p):
    return pd.read_csv(p,dtype={'study':str},float_precision='round_trip')
def ref(name):
    return read(root/'results'/(name+'.csv'))
metrics=['brier','mae','bias','auc','forecast','observed']
data=read(here/'scores55.csv')
cohorts=read(root/'plan/cohorts.csv')
studies=set(cohorts.study)
groups={'all':studies}
for d,g in cohorts.groupby('domain'):
    groups[d]=set(g.study)
for e in studies:
    groups['omit'+e]=studies-{e}
groups.update({e:{e} for e in studies})
assert len(studies)==5 and len(data)==2160
s=ref('summary')
dec=ref('decision')
assert len(s)==468 and len(dec)==16
primary=['Gene','Main','Stack']
eps=1.e-10
def check(a,b):
    np.testing.assert_allclose(a,b,atol=2.e-11,rtol=0,equal_nan=True)
def won(group):
    a=group.loc['Projected',['brier','mae']]
    return ((group.loc[primary,['brier','mae']]-a)>eps).all().all()
ht=data.pivot(index=['study','draw'],columns='method',values=['brier','mae']).sort_index()
contrast=ref('contrasts').set_index(['study','draw']).sort_index()
var=ref('variation').set_index(['study','quantile']).sort_index()
assert len(contrast)==120 and len(var)==10
joint=np.ones(len(ht),dtype=bool)
for t in data.method.unique():
    win=np.ones(len(ht),dtype=bool)
    for m in ['brier','mae']:
        d=ht[(m,'Projected')]-ht[(m,t)]
        check(d,contrast[m+'_'+t])
        win&=d.to_numpy()<-eps
        if t in primary:
            q=d.groupby(level='study').quantile([.1,.9]).to_numpy()
            check(q,var[m+'_'+t])
    if t in primary:
        check(win,contrast['win_'+t])
        joint&=win
check(joint,contrast.joint)
flags=pd.Series(joint,index=ht.index)
for label,group in groups.items():
    for draws in [1,24]:
        rows=data[data.study.isin(group) & (data.draw<=draws)]
        per_study=rows.groupby(['study','method'])[metrics].mean()
        overall=per_study.groupby(level='method').mean()
        recorded=s[(s.study==label)&(s.draws==draws)].set_index('method').sort_index()
        assert list(recorded.index)==list(overall.index)
        check(overall[metrics],recorded[metrics])
        if len(group)>1:
            saved=dec[(dec.group==label)&(dec.draws==draws)]
            assert len(saved)==1
            win=sum(won(per_study.loc[e]) for e in group)
            fractions=[flags.loc[e].iloc[:draws].mean() for e in group]
            check([len(group),np.ceil(2*len(group)/3),win,int(won(overall)),
                   sum(f>.5 for f in fractions),np.mean(fractions)],
                  saved[['n','need','pass_count','macro','majority','joint_fraction']].to_numpy(float)[0])
print('PASS summary, contrasts, variation and decision checks',len(s),len(contrast),len(var),len(dec))
print(s[(s.study=='all')&s.method.isin(primary+['Projected'])][['method','draws','brier','mae']].to_string(index=False))
