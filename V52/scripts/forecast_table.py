"""Reporting repair for an empty table promoted to object columns in pandas 1.5.
Never recode a missing forecast. The original per-study files remain intact.
"""
import pandas as pd,numpy as np
from score import cohorts,results,tables,persist
def forecasts():
 a=[pd.read_csv(results/f'forecasts{e}.csv') for e in cohorts]
 b=pd.read_csv(results/'primary.csv')
 for e,g in zip(cohorts,a):
    assert len(g)==(16 if int(b[b.study==int(e)].rows.iloc[0])>0 else 0)
 m=pd.concat([g for g in a if len(g)],ignore_index=True)
 q=m.drop(columns='draw').groupby(['study','rule'],sort=False).mean(numeric_only=True).reset_index()
 for count in ['validRank','comparisons']:
    q[count]=q[count]*8
    assert np.array_equal(q[count].to_numpy(),m.groupby(['study','rule'],sort=False)[count].sum().to_numpy())
    q[count]=q[count].astype(int)
 assert (q.comparisons==448).all() and (q.validRank<=448).all()
 persist(q,'forecast_summary')
 print(q[['study','rule','brier','constant','rankLoss','rateMAE','validRank']].to_string(index=False))
def safe_tables(stage):
 if stage!='main':return tables(stage)
 try:tables(stage)
 except AttributeError as err:
    if 'validRank' not in str(err):raise
    print('Applying documented pandas empty-table reporting repair')
 forecasts()
if __name__=='__main__':forecasts()
