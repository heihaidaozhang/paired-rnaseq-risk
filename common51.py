"""Re-score any budget against a uniform pair of disjoint reference blocks."""
import pandas as pd,numpy as np
from budget51 import sets,masks,subset,out
def main():
    x=pd.read_csv('results/budget_partition.csv')
    fixed=pd.read_csv('cache/fixed.csv')
    rows=[]
    for r in fixed.itertuples():
        p,y=[np.array([getattr(r,l+str(i)) for i in range(r.m)]) for l in 'py']
        n=len(p)
        a,d,_=subset(p,y,sets(n,2))
        second=np.mean((a-d)**2)
        for b in [6,8,10]:
            if n-b<2:continue
            ix=sets(n,b)
            g=x.query('study==@r.study and partition==@r.draw and b==@b').copy()
            z=g[g.rule=='zero'].loss.item()
            # Verify the conditional variance identity by direct enumeration.
            rest=np.nonzero((masks(ix)[:,None]&(1<<np.arange(n)))==0)[1].reshape(len(ix),n-b)
            i,j=sets(n-b,2).T
            l,h=rest[:,i],rest[:,j]
            pair=.5*((p[l]-y[h])**2+(p[h]-y[l])**2-(y[l]-y[h])**2)
            add=pair.var(axis=1).mean()
            assert abs(second-z-add)<1e-12
            raw,delta,_=subset(p,y,ix)
            for rule,A in zip(['raw','signed','half','positive'],[raw,raw-delta,raw-.5*delta,np.maximum(0,raw-delta)]):
                assert abs(np.mean((A[:,None]-pair)**2)-g[g.rule==rule].loss.item()-add)<1e-12
            g['pairLoss']=g.loss+add
            g['referenceIncrement']=add
            g['vsZero']=z-g.loss
            rows.append(g)
    k=['study','b','t','k','rule']
    q=pd.concat(rows).groupby(k)[['loss','referenceIncrement','pairLoss','vsZero']].mean().reset_index()
    q.to_csv(out/'common_reference.csv',index=False)
    print('PASS',len(rows),'partition-budget cells with pair reference')
    print(q.loc[q.groupby(['study','b']).pairLoss.idxmin(),k+['loss','pairLoss']].to_string(index=False))
if __name__=='__main__':main()
