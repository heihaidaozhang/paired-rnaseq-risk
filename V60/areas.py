"""Sensitivity of fixed-model gains to changes of the study mixture."""
from pathlib import Path as P
import sys,pandas as pd,numpy as np
from theory.transport import certificate
def areas(path):
    p=P(path)
    df=pd.read_csv(p/'contrasts.csv').query('endpoint=="QL"')
    rows=[]
    for name,ids in [('four_skin',[145091,197056,268958,132195]),('three_with_guides',[145091,197056,268958])]:
        t=df.copy()
        t.study=t.study.replace({145092:145091})
        t=t.groupby(['study','comparator'])[['brier','rate']].mean()
        for c in ['Main','MainCal','QLPlus']:
            g=t.xs(c,level=1).loc[ids].values
            for index in range(3):
                f=g if index==2 else g[:,index:index+1]
                z=certificate(f[:,None,:])
                w=certificate(f[:,None,:],rho=min(z['radius'],1))
                rows.append(dict(application=name,comparator=c,metric=['Brier','Rate','Both'][index],average=z['margin'],radius=z['radius'],worst_at_radius=w['margin'],leave_one_min=min(np.delete(f,j,axis=0).mean(0).min() for j in range(len(ids))),weights='|'.join('%s=%.10g'%(i,k) for i,k in zip(ids,w['weights']))))
    pd.DataFrame(rows).to_csv(p/'sensitivity.csv',index=False,lineterminator='\n',float_format='%.12g')
if __name__=='__main__':areas(sys.argv[1])

