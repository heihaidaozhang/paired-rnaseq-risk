"""Exhaustive small instances, direct scores, KKT checks in analysis and a separate constrained optimization."""
from analysis import *
from bounds import margins, terms
from scipy.stats import mannwhitneyu
def near(a,b,t=2e-10):
    if not np.allclose(a,b,atol=t,rtol=0):raise ValueError((a,b))
def tests():
    rng=np.random.default_rng(53002);checks=0
    for n in range(2,10):
        p=rng.uniform(.01,.99,(3,n))
        for what in ['Brier','Log']:
            a,d=terms(p,what)
            for k in range(n+1):
                u=np.array(list(itertools.combinations(range(n),k)),int)
                l=np.zeros((len(u),n))
                l[np.arange(len(u))[:,None],u]=1
                def cost(s):
                    if what=='Brier':return ((s-l[:,None,:])**2).mean((1,2))
                    return -np.log(np.where(l[:,None,:],s,1-s)).mean((1,2))
                g=cost(p.mean(1)[:,None])-cost(p)
                for y,z in zip(l,g):
                    r=margins(a,d,y)
                    near([r['lower'],r['upper'],r['gain']],[min(g),max(g),z])
                    change=l[(g>1.e-14)!=(z>1.e-14)]
                    assert r['swaps']==(-1 if not len(change) else min(abs(change-y).sum(1))//2)
                    checks+=1
    print('Exhaustive observed configurations checked',checks)
    for n in [3,9]:
        x,y=rng.random((2,n));gap=np.sqrt(np.mean((x-y)**2))
        for frac in [0,.15,.6,1.,1.1]:
            def sq(v):return np.mean(v**2)
            def con(v):
                u,t=v[:n],v[n:2*n]
                return [v[-1]-sq(u-x),v[-1]-sq(t-y),(gap*frac)**2-sq(u-t)]
            if frac==0:
                def con(v):return np.r_[v[-1]-sq(v[:-1]-x),v[-1]-sq(v[:-1]-y)]
            b=2*n if frac else n
            res=minimize(lambda v:v[-1],np.full(b+1,.5),method='SLSQP',constraints={'type':'ineq','fun':con},bounds=[(0,1)]*(b+1),options={'ftol':1e-12,'maxiter':500})
            assert res.success,res.message
            near(res.fun,(gap*max(1-frac,0))**2/4,1e-8)
    print('Minimax problems checked 10')
def core(m):
    df=pd.read_csv(R/'benchmark_first.csv')
    old=pd.read_csv(B/'expected/transfer_summary.csv')
    f=np.load(B/'payload/frozen_source.npz')
    for idx,e in enumerate(keys):
        i,y=target(e)
        p=f['p'][:,i]
        b=df.query('target==@e').set_index('method')
        for a,k in [('brier','brier'),('forecast','meanP'),('bias','bias'),('absError','rateMAE')]:
            near(b.loc['Frozen',a],old.loc[idx,k])
        near(1-b.loc['Frozen','auc'],old.loc[idx,'rankLoss'])
        near(b.loc['History','brier'],old.loc[idx,'historyBrier'])
        near(b.loc['Logistic','brier'],b.loc['Frozen','brier'],1e-7)
        for name,s in extras(m,i).items():
            points=[(np.mean((v-h)**2),abs(v.mean()-h.mean())) for v in s for h in y[0]]
            near(np.mean(points,0),b.loc[name,['brier','absError']].values.astype(float))
            auc=np.mean([mannwhitneyu(v[h==1],v[h==0],method='asymptotic').statistic/(sum(h)*sum(1-h)) for v in s for h in y[0]])
            near(auc,b.loc[name,'auc'])
        freq=np.array([np.delete(f['y'][:,i],j,axis=0).mean(0) for j in range(14)])
        near(freq,extras(m,i)['Frequency'])
    for e in [244679,283313]:
        raw=pd.read_csv(B/'expected/pool_scores.csv').query("quantity=='gainBrier' and study==@e").iloc[0]
        out=pd.read_csv(R/'benchmark_pool.csv').query("method=='OwnMean' and target==@e").iloc[0]
        near([raw.minimum,raw.maximum,raw['mean']],[out.minDelta,out.maxDelta,out.meanDelta])
    print('Direct first-assignment Brier, mean error and U statistics checked, 72 rows. V52 scores and pool extrema agree.')
if __name__=='__main__':
    tests()
    z,y,w,*_=training()
    core(models(z,y,w)[0])