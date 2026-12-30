"""Optional patient-matrix replay. Run against a V59 directory after reproduce.py fits."""
import sys,os
from pathlib import Path as P
import pandas as pd,numpy as np
v=P(sys.argv[1]).resolve()
out=P(sys.argv[2]).resolve()
out.mkdir(exist_ok=True,parents=True)
os.environ['V57']=str(v/'upstream/V57')
sys.path.insert(0,str(v));os.chdir(v)
from run59 import assignments,forecast,labels,key,SimpleNamespace,perms
from residual59 import blocks,library
rows=[]
for e in ['197056','268958','145091','145092','287022','132195']:
    it=blocks() if e=='132195' else ((j,z,None) for j,z in assignments(e))
    for j,z,t in it:
        if j>12:continue
        pred=(library(False,z,t) if e=='132195' else forecast(e,z['aux']))[12]
        y=labels(SimpleNamespace(study=e,target=key(e,z['full'])))['QL']
        for m in ['MainCal','Main','VoomPlus','QLPlus']:
            p=pred[m]
            d=p-y
            mean=d.mean(1,keepdims=True)
            r=(mean**2).mean()
            c=((d-mean)**2).mean()
            assert abs(r+c-(d*d).mean())<1e-14
            rows.append(dict(study=int(e),assignment=j,model=m,centered=c,rate_squared=r,brier=c+r,
                             mae=abs(mean).mean(),bias=mean.mean(),observed=y.mean()))
df=pd.DataFrame(rows)
assert len(df)==288
df.groupby(['study','model'],as_index=False).mean().drop(columns='assignment').to_csv(out/'partition.csv',index=False,float_format='%.12g',lineterminator='\n')
print('Checked the Brier partition for all',len(df),'model allocations.')

