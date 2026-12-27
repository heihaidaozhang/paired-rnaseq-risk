from analysis import *
def terms(p,loss):
    q=p.mean(1,keepdims=True)
    def cost(v):
        if loss=='Brier':return v**2,(1-v)**2
        v=np.clip(v,1e-12,1-1e-12)
        return -np.log1p(-v),-np.log(v)
    a,b=cost(p);c,d=cost(q)
    return (c-a).mean(),(d-c-b+a).mean(0)/p.shape[1]
def margins(a,d,y):
    k=int(sum(y));g=a+d@y
    u=np.sort(d[y==1]);v=np.sort(d[y==0])
    if g>1e-14:u=u[::-1]
    else:v=v[::-1]
    t=min(len(u),len(v))
    path=g+np.cumsum(v[:t]-u[:t])
    ix=np.flatnonzero((path>1e-14)!=(g>1e-14))
    s=np.sort(d);top=a+np.r_[0,s[::-1].cumsum()]
    ok=np.flatnonzero(top>1e-14)
    return dict(events=k,gain=g,lower=a+s[:k].sum(),upper=top[k],swaps=int(ix[0]+1) if len(ix) else -1,minFeasible=min(ok) if len(ok) else -1,maxFeasible=max(ok) if len(ok) else -1)
def geometry(x,y):
    gap=x-y
    return dict(rateP=x.mean(),rateA=y.mean(),worstMean=abs(gap.mean())/2,regret=(gap**2).mean()/4,level=gap.mean()**2/4,shape=gap.var()/4)
def main():
    f=np.load(B/'payload/frozen_source.npz')['p']
    ans=[]
    for e in keys:
        i,y=target(e)
        for loss in ['Brier','Log']:
            a,d=terms(f[:,i],loss)
            for j,v in enumerate(y[0]):ans.append(dict(target=e,panel=j+1,loss=loss,genes=len(i),**margins(a,d,v)))
    save(ans,'margins')
    print(pd.DataFrame(ans).query("loss=='Brier'").round(6).to_string(index=False))
    i,x=target('306437P');h,y=target('306437A')
    assert np.array_equal(i,h)
    m=np.load(B/'replay/casemix.npz')
    assert np.array_equal(i,m['si'])
    l=pd.read_csv(B/'expected/mix_layout.csv')
    def vec(k):
        return np.array([m['y'+str(int(z))] for z in l[l.psoriasis==k].sort_values('draw').code],float)
    a=vec(12);b=vec(0)
    bench=pd.read_csv(R/'benchmark_first.csv')
    out=[]
    z,yy,w,_,_=training()
    pred=extras(models(z,yy,w)[0],i)
    for method in ['Isotonic','Spline','Frequency']:
        # Regenerate curves rather than estimate them from target summaries.
        p=pred[method]
        delta=(p-f[:,i]).mean(0)
        base=(p**2-f[:,i]**2).mean()
        for view,t,u in [('first',x[0,0],y[0,0]),('average',x.mean((0,1)),y.mean((0,1))),('matched',a.mean(0),b.mean(0))]:
            pp=base-2*delta@t/len(t);pa=base-2*delta@u/len(u)
            if view=='first':
                for e,v in [('306437P',pp),('306437A',pa)]:
                    assert abs(bench.query('target==@e and method==@method').deltaBrier.item()-v)<1e-10
            shift=-2*delta.mean()*(t-u).mean()
            local=-2*np.mean((delta-delta.mean())*((t-u)-(t-u).mean()))
            assert abs(pp-pa-shift-local)<1e-12
            out.append(dict(method=method,view=view,deltaP=pp,deltaA=pa,difference=pp-pa,levelTerm=shift,shapeTerm=local,**geometry(t,u)))
    save(out,'reversal')
    print(pd.DataFrame(out).round(6).to_string(index=False))
    save([dict(draw=j+1,**geometry(t,u)) for j,(t,u) in enumerate(zip(a,b))],'path_geometry')
if __name__=='__main__':main()