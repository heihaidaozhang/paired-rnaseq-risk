"""Post hoc influence and exact two-level-outcome checks. No observation is removed from the primary estimate."""
from itertools import combinations,product
from fractions import Fraction as F
from pathlib import Path
import numpy as np,pandas as pd
from score51 import save,vec
def exact():
    n=0
    for a,b in [(F(0),F(1)),(F(1,5),F(7,10)),(F(1,2),F(1,2))]:
        for ones in combinations(range(4),2):
            y=[b if i in ones else a for i in range(4)]
            for p in product([F(0),F(1,3),F(1)],repeat=4):
                def bu(i,j):
                    B=((p[i]-y[j])**2+(p[j]-y[i])**2)/2
                    return B,B-(y[i]-y[j])**2/2
                s=F(0)
                for i,j in combinations(range(4),2):
                    l,u=bu(i,j)
                    h=bu(*sorted(set(range(4))-{i,j}))[1]
                    s+=((l-h)**2-(u-h)**2)/6
                assert s==(b-a)**4/6
                n+=1
    print('PASS two-level identity',n)
def main():
    exact()
    x=pd.read_csv('results/scores.csv')
    a=pd.read_csv('cache/study.csv')
    f=x.query("role=='fresh' and selection==.05 and model=='QL'").copy()
    t=a.query("role=='fresh' and selection==.05 and rows>0")
    k=a.query("role=='fresh' and selection==.01 and rows>0 and validation==.05")
    eligible=set(zip(k.study,k.draw))
    f=f.merge(t[['study','draw','validation','y0','y1','y2','y3']],on=['study','draw','validation'],validate='one_to_one')
    f['allLists']=[(e,d) in eligible for e,d in zip(f.study,f.draw)]
    z=np.sort(vec(f,'y'),axis=1)
    ok=(z[:,0]==z[:,1])&(z[:,2]==z[:,3])&(z[:,2]>z[:,1])
    f['balanced']=ok;f['twoLevelGain']=np.where(ok,(z[:,2]-z[:,0])**4/6,np.nan)
    np.testing.assert_allclose(f.loc[ok,'gain'],f.loc[ok,'twoLevelGain'],atol=1.e-13)
    f['leaveOneMean']=f.groupby(['study','validation']).gain.transform(lambda a:(a.sum()-a)/(len(a)-1))
    save(f[['study','draw','validation','rows','gain','allLists','balanced','twoLevelGain','leaveOneMean']],'influence')
    ans=[]
    for (e,v),g in f.groupby(['study','validation']):
        for lab,b in [('all',g),('common',g[g.allLists]),('other',g[~g.allLists]),('tenPlus',g[g.rows>=10]),('hundredPlus',g[g.rows>=100])]:
            if not len(b):continue
            ans.append(dict(study=e,validation=v,population=lab,draws=len(b),wins=sum(b.gain>1.e-14),ties=sum(abs(b.gain)<=1.e-14),balanced=sum(b.balanced),mean=b.gain.mean(),median=b.gain.median(),min=b.gain.min(),max=b.gain.max(),leaveMin=(b.gain.sum()-b.gain.max())/(len(b)-1),leaveMax=(b.gain.sum()-b.gain.min())/(len(b)-1),medianRows=b.rows.median()))
    save(pd.DataFrame(ans),'sensitivity')
if __name__=='__main__':main()

