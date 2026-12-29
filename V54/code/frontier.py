"""Exact enumeration of contiguous codes. All labels visible. No external predictions."""
from base import *
import numpy as np,pandas as pd,itertools
from scipy.optimize import minimize_scalar,brentq
def frontier():
    a=np.load(B/'replay/casemix.npz')
    z=pd.read_csv(B/'expected/mix_layout.csv')
    y=np.array([[a['y'+str(r)] for r in z[z.psoriasis==k].sort_values('draw').code] for k in range(13)],dtype=float)
    assert y.shape==(13,24,4504)
    u=y.mean(1);rate=y.mean(2)
    n,g=u.shape
    groups=[(i,j) for i in range(n) for j in range(i+1,n+1)]
    def err(ij,t):
        i,j=ij
        return abs(rate[i:j]-t).mean(1).max()
    def block(ij):
        i,j=ij
        res=minimize_scalar(lambda t:err(ij,t),bounds=(0,1),method='bounded',options={'xatol':1e-14})
        q=u[i:j].mean(0)
        return res.fun,res.x,q,((u[i:j]-q)**2).mean()*(j-i)/n
    D={ij:block(ij) for ij in groups}
    def constrained(ij,cap):
        i,j=ij
        low,t,q,b=D[ij];r=q.mean()
        if low>cap+2e-10:return np.inf,np.inf,0
        if err(ij,r)<=cap:return b,err(ij,r),r
        v=t if cap<=low+1e-10 else brentq(lambda v:err(ij,v)-cap,*sorted([r,t]),xtol=1e-13)
        w=brentq(lambda a:(q+a).clip(0,1).mean()-v,-1.,1.)
        adj=(q+w).clip(0,1)
        loss=((u[i:j]-adj)**2).mean()*(j-i)/n
        assert abs(adj.mean()-v)<1e-10 and err(ij,v)<=cap+1.e-8 and loss>=b-1e-10
        return loss,err(ij,v),v
    pool={}
    def point(ids,cap):
        pack=[pool.setdefault((ij,cap),None) or cached(ij,cap) for ij in ids]
        return sum(x[0] for x in pack),max(x[1] for x in pack),ids,tuple(x[-1] for x in pack)
    def cached(ij,cap):
        out=constrained(ij,cap);pool[ij,cap]=out
        return out
    rows=[];codes=[]
    for bits in range(5):
        choices=[]
        for cuts in itertools.combinations(range(1,n),min(2**bits,n)-1):
            ids=list(zip((0,)+cuts,cuts+(n,)));choices.append(ids)
            meanBound=max(np.ptp(rate[i:j].mean(1))/2 for i,j in ids)
            codes.append(dict(bits=bits,cuts=' '.join(map(str,cuts)) or '-',meanOnly=meanBound,
                bestMAE=max(D[p][0] for p in ids),bestExcess=sum(D[p][3] for p in ids)))
        best=min(max(D[p][0] for p in ids) for ids in choices)
        for name,cap in [('minimum',best),('free',1.),('0.05',.05),('0.10',.10),('0.15',.15),('0.20',.20),('0.25',.25)]:
            loss,ma,ids,means=min(point(ids,cap) for ids in choices)
            ok=np.isfinite(loss)
            rows.append(dict(bits=bits,bins=len(ids),plans=len(choices),rule=name,feasible=ok,limit=cap,
               maxMAE=ma if ok else None,avgExcess=loss if ok else None,actualBrier=loss+np.mean(u*(1-u)) if ok else None,
               cuts=' '.join(str(i) for i,j in ids if i) if ok else '-',means=' '.join('%.9f'%v for v in means) if ok else '-'))
    r=P('results');r.mkdir(exist_ok=True)
    for df,label in [(pd.DataFrame(codes),'partitions'),(pd.DataFrame(rows),'frontier')]:
        df.to_csv(r/(label+'.csv'),index=False,lineterminator='\n',float_format='%.12g')
    print(df.query("rule in ['minimum','free','0.10']")[['bits','rule','feasible','maxMAE','avgExcess','actualBrier','cuts']].round(6).to_string(index=False))
if __name__=='__main__':frontier()