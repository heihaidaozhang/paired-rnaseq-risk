"""Independent verification by affine envelopes and interval dynamic programming."""
import pandas as pd,numpy as np
from pathlib import Path
from scipy.optimize import linprog
def check(rates,ref):
    n,d=rates.shape
    m=np.arange(d+1)
    rates=np.sort(rates,axis=1)
    c=np.c_[np.zeros(n),rates.cumsum(axis=1)]
    intercept=(c[:,[-1]]-2*c)/d
    slopes=(2*m-d)/d
    v=np.full((n,n+1),np.inf)
    for i in range(n):
        for j in range(i+1,n+1):
            eq=linprog([0,1],np.c_[slopes,-np.ones(d+1)],-intercept[i:j].max(axis=0),bounds=(0,1),method='highs')
            assert eq.success
            v[i,j]=eq.fun
    dp=np.full((n+1,n+1),np.inf);dp[0,0]=0
    for a in range(1,n+1):
        for j in range(a,n+1):dp[a,j]=np.maximum(dp[a-1,:j],v[:j,j]).min()
    out=dp[np.minimum(n,2**np.arange(5)),n]
    print('LP and DP independent minima',out,'largest deviation',max(abs(out-ref)))
    assert max(abs(out-ref))<1e-7
if __name__=='__main__':
    path=Path('base52')
    z=pd.read_csv(path/'expected/mix_layout.csv')
    z=z[z.psoriasis.between(0,12)]
    with np.load(path/'replay/casemix.npz') as f:
        r=z.assign(rate=[f['y'+str(a)].mean() for a in z.code]).groupby('psoriasis').rate.apply(list)
    check(np.array(r.tolist()),pd.read_csv('results/frontier.csv').query("rule=='minimum'").maxMAE.values)


