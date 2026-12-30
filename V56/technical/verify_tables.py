"""Offline internal consistency checks on published summary CSVs only."""
from pathlib import Path
import pandas as pd
import numpy as np
if not __debug__: raise RuntimeError('Run with assertions enabled')
files=Path(__file__).resolve().parent/'tables'
def read(name):return pd.read_csv(files/(name+'.csv'))
def close(a,b):np.testing.assert_allclose(a,b,rtol=1e-9,atol=1e-9,equal_nan=True)
def checkmeans(df,out,idx):
    for n in [1,24]:
        expected=df[df.draw<=n].drop(columns='draw').groupby(idx).mean(numeric_only=True).sort_index()
        got=out[out.draws==n].set_index(idx).sort_index()
        assert expected.index.equals(got.index)
        close(expected.values,got[expected.columns].values)
s=read('scores')
c=read('counts')
assert len(c)==120 and len(s)==120*7*4 and c.common_tests.eq(10484).all() and c.common_scored.eq(3619).all()
assert s.groupby(['study','draw','scenario']).method.nunique().eq(4).all()
close(s.hits/s.denominator,s.rate)
assert np.all(s.mae+1e-10>=abs(s.forecast-s.rate))
assert np.all(s.brier+1e-10>=s.mae**2)
assert s.groupby(['study','draw','scenario']).hits.nunique().eq(1).all()
ss=s.pivot(index=['study','draw','method'],columns='scenario',values='hits')
for small,large in [('common01','common'),('commonFC','common'),('common','common10'),('tested','mapped'),('mapped','native')]:
    assert (ss[small]<=ss[large]).all()
checkmeans(s,read('overview'),['study','scenario','method'])
d=read('direction')
checkmeans(d,read('orientation'),['study'])
close(d.negative_significant+d.same_significant,d.any_significant)
sub=s.query('scenario=="common" and method=="Projected"')
close(sub.rate,d.same_significant)
checkmeans(read('programs'),read('program_means'),['study','program'])
extra=read('extras')
assert len(extra)==63
close(extra.hits/extra.denominator,extra.rate)
close(extra.rate-extra.reference,extra.delta)
for row in read('extra_means').itertuples():
    z=extra[(extra.study==row.study)&(extra.scenario==row.scenario)]
    close([len(z),z.rate.mean(),z.reference.mean(),z.rate.min(),z.rate.max(),z.delta.mean()],[row.repeats,row.mean,row.ref,row.min,row.max,row.diff])
m=read('markers')
assert m.pairs.sum()==220 and len(m)==10
close(m.lesion-m.control,m['mean'])
p=read('pigmentation').query('study==311770')
assert p.source_direction.eq(0).sum()==4 and p.query('gene=="PMEL"').source_direction.item()==1
assert p.first_logFC.lt(-3).all() and p.first_q.lt(.0025).all()
r=read('common_refit')
close(r.refit_rate,r.refit_hits/r.scored)
close(r.common_hits,sub[sub.draw==1].hits)
print('PASS: 12 tables, 120 original assignments, 63 secondary samples and five common refits')
