"""Unit and integration checks independent of any new outcomes."""
from transfer import *
from fractions import Fraction as F
from itertools import product
def rational():
 # Exact integration over a two-state source with within-block dependence and an unrelated outcome law.
 def expectation(A,f):return sum((w*f(x) for x,w in A),F(0))
 S=[((F(2,7),F(4,5)),F(1,3)),((F(3,5),F(1,7)),F(2,3))]
 T=[(F(1,6),F(3,8)),(F(3,4),F(5,8))]
 m=expectation(S,lambda x:x[0]);a=expectation(S,lambda x:x[1]);b=expectation(T,lambda x:x)
 risk=lambda c:expectation(S,lambda x:(x[0]-c)**2)
 assert risk(b)-risk(a)==(b-a)*(a+b-2*m)
 cross=expectation(S,lambda x:expectation(T,lambda u:expectation(T,lambda v:(x[0]-u)*(x[0]-v))))
 assert cross==risk(b)
 A=F(1,11);B=F(3,13)
 dist=lambda u,v:expectation(S,lambda x:(A-(x[0]-u)*(x[0]-v))**2-(B-(x[0]-u)*(x[0]-v))**2)
 gap=expectation(T,lambda u:expectation(T,lambda v:dist(u,v)))
 assert gap==(A-risk(b))**2-(B-risk(b))**2
 coupled=expectation(S,lambda x:(x[0]-x[1])**2)-expectation(S,lambda x:(x[1]-a)**2)
 assert coupled!=risk(a)
 print('PASS exact reference, shift and squared differences. Failure under paired leakage',coupled-risk(a))
def exhaustive(p,y):
 sets=lambda i:list(combinations(i,2))
 def B(i):
    return np.mean([(p[j]-y[k])**2 for j in i for k in i if j!=k])
 def D(i):return np.var(y[list(i)],ddof=1)
 def U(i):return B(i)-D(i)
 allset=set(range(len(p)))
 lookup={};scores=[]
 for six in combinations(range(len(p)),6):
    h=U(allset-set(six));vals=[]
    for t in combinations(six,4):
        if t not in lookup:
            c=[(B(i)-U(set(t)-set(i)))*2*D(i)-D(i)**2 for i in sets(t)]
            lookup[t]=np.mean(c)>1e-14
        ab=set(six)-set(t)
        vals.append(B(ab)-int(lookup[t])*D(ab))
    vals=np.array(vals)
    scores.append([(max(U(six),0)-h)**2,np.mean((vals-h)**2),(vals.mean()-h)**2])
 return np.mean(scores,axis=0)
def test():
 rational()
 rng=np.random.default_rng(52)
 for j in range(7):
    p,y=rng.random((2,8))
    if j==1:y*=0
    if j==2:p=y.copy()
    if j==3:y.fill(.8)
    if j==4:p=np.round(p);y=np.round(y)
    res=reference_loss(p,y);c=exhaustive(p,y)
    np.testing.assert_allclose(c,[res[k] for k in ['positive','sign_split','sign_averaged']],rtol=0,atol=2e-13)
    assert abs(res['allocation']-c[1]+c[2])<2e-13 and res['allocation']>=-1e-14
    a=old_allocations(p,y);rr=cross_risk(a,p,np.array([.1,.9]))
    assert abs(rr['internal_delta']-res['delta'])<1e-13
 print('PASS independent brute force on random, tied and degenerate eight-block designs')
 p=np.round(rng.uniform(size=(8,19)),1);y=rng.integers(0,2,(8,19));y[0]=0;y[2]=1
 for off in [True,False]:
    z=score_predictions(p,y,off)
    m=[];rank=[];const=[]
    for i,q in enumerate(p):
        for j,t in enumerate(y):
            if off and i==j:continue
            m.append(((t-q)**2).mean());const.append(((t-q.mean())**2).mean())
            if t.max()!=t.min():
                dif=q[t==1,None]-q[None,t==0]
                rank.append(((dif<0)+.5*(dif==0)).mean())
    np.testing.assert_allclose([z['rankLoss'],z['brier'],z['constant']],[np.mean(rank),np.mean(m),np.mean(const)],atol=1e-14)
 print('PASS direct Brier and pairwise ranking, ties and undefined rankings')
 x=pd.read_csv('frozen/v51/cache/fixed.csv')
 old=pd.read_csv('frozen/v51/expected/budget_partition.csv').query('b==6')
 dif=[]
 for r in x.itertuples():
    u=old[(old.study==r.study)&(old.partition==r.draw)].set_index('rule').loss.to_dict()
    v={l['rule']:l['loss'] for l in budget.compare(*(np.array([getattr(r,t+str(k)) for k in range(r.m)]) for t in 'py'),6)}
    assert u.keys()==v.keys()
    dif.extend(abs(u[k]-v[k]) for k in v)
 assert max(dif)<1e-12
 print('PASS historical comparison',len(dif),'values, maximum absolute deviation',max(dif))
if __name__=='__main__':test()
