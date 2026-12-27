"""Supplementary conditional finite-archive evaluation. Independent random assignments.
See plan/Finite.md. Does not update any locked prediction or classification.
"""
from score import *
from compute import fits
from seal import seal,check,stamp
from jobs51 import write
from itertools import permutations
eligible=['177040','137143','141221']
methods=['positive','sign_split','sign_averaged','raw','signed','half','zero','pilotVariance','weight_split','weight_averaged']
def init(public=False):
 if not public:assert not P('plan/Finite.sha256').exists() and not list(P('fit').glob('finite*'))
 paths=[P(t) for t in ['plan/Analysis.sha256','plan/Finite.md','scripts/finite.py','plan/Finite.utc']]
 for e in eligible:
    n=int(P(f'ext/{e}.cfg').read_text().split()[2])
    z=np.load(f'work/design{e}.npz');d=z['D']
    pool=np.setdiff1d(np.arange(n),d)
    rng=np.random.default_rng([52,int(e),2])
    jobs=[]
    for j in range(32):
        b=rng.permutation(pool)[:96].reshape(8,12)
        assert len(np.unique(np.r_[d,b.ravel()]))==108
        for k,row in enumerate(b):
            jobs.extend([(f'{j}P{k}',np.r_[d,row[:6]]),(f'{j}Y{k}',row)])
    assert len(jobs)==512
    write('finite',e,jobs); paths.append(P(f'ext/finite{e}.txt'))
 if not public:
    P('plan/Finite.utc').write_text(stamp())
    seal(paths,'plan/Finite.sha256')
def fit_more(workers):
 for e in eligible:
    fits('finite',e,workers,'q')
    d=fit(e,'main','0D')
    rows=[]
    for j in range(32):
        A,B=readblocks(e,'finite',j)
        rows.append(eval_block(e,'finite',j,d,A,B,.05,.05)[0])
        assert rows[-1]['rows']>0
    v=pd.DataFrame(rows)
    persist(v,'finite'+e)
    keys=['study','stage','draw','alpha','beta','rows']+[x+str(k) for x in 'py' for k in range(8)]
    v[keys].to_csv(f'replay/finite{e}.csv',index=False,lineterminator='\n',float_format='%.17g')
def stats(p,y):
 ix=budget.sets(8,6);mask=budget.masks(ix)
 B,D,pv=budget.subset(p,y,ix);U=B-D
 val=dict(raw=B,signed=U,positive=np.maximum(U,0),zero=np.zeros_like(B),half=B-D*.5,pilotVariance=pv)
 test=budget.sets(8,2)
 h,d,_=budget.subset(p,y,test)
 ref=(h-d)[::-1] # combinations ordered lexicographically by first six vs remaining two
 assert np.all((mask & budget.masks(test)[::-1])==0)
 B2=np.zeros(256);D2=np.zeros(256)
 B2[budget.masks(test)]=h;D2[budget.masks(test)]=d
 pars=budget.fit_parameters(p,y,4,2)
 assign=np.array([[sum(1<<int(j) for j in pair) for pair in combinations(six,2)] for six in ix])
 for m,w in zip(['weight','sign'],pars):
    a=B2[assign]-w[assign^mask[:,None]]*D2[assign]
    val[m+'_split']=a;val[m+'_averaged']=a.mean(1)
 values=[val[m].reshape(28,-1) for m in methods]
 mom=np.array([[x.mean(),(x**2).mean(),((x-ref[:,None])**2).mean()] for x in values])
 return p.mean(),y.mean(),np.mean(p*p),mom
def finite(data,verify=False):
 p,y,v,W=data;n=len(y)
 H=(v[:,None]+v[None,:])/2-p[:,None]*y-y[:,None]*p+y[:,None]*y
 np.fill_diagonal(H,0)
 S=H.sum();tot=H.sum(1)
 r=S/(n*(n-1));leave=(S-2*tot)/((n-1)*(n-2))
 r2=np.sum(H*(S-2*tot[:,None]-2*tot[None,:]+2*H))/(n*(n-1)*(n-2)*(n-3))
 a,b,f=np.moveaxis(W,-1,0)
 ar=(a*leave[:,None]).mean(0)
 mse=b.mean(0)-2*ar+r2;dis=f.mean(0)
 if verify:
    z=tuple(range(n))
    I,J,K,L=np.array(list(permutations(z,4)),dtype=int).T
    check4=np.mean(H[I,J]*H[K,L])
    assert abs(check4-r2)<2e-13
    I,J,K=np.array(list(permutations(z,3)),dtype=int).T
    check3=(a[I]*H[J,K,None]).mean(0)
    assert np.max(abs(check3-ar))<2e-13
    assert abs(H[I,J].mean()-r)<2e-13
 return np.row_stack([np.full(len(methods),r),np.full(len(methods),r2),mse,dis,mse-mse[0],dis-dis[0],dis-dis[0]-mse+mse[0]])
def jack(a):
 n=len(a)
 return np.sqrt((n-1)/n*np.sum((a-a.mean(0))**2,axis=0))
def evaluate():
 records=[]
 for e in eligible:
    for label,n in [('main',8),('finite',32)]:
        v=pd.read_csv(f'results/{label}{e}.csv',float_precision='round_trip')
        t=v.query('alpha==.05 and beta==.05')
        assert len(t)==n and t.rows.min()>0
        samples=[]
        for z in t.itertuples():
            st=stats(*[np.array([getattr(z,c+str(i)) for i in range(8)]) for c in 'py'])
            assert max(abs(st[3][:,2]-np.array([getattr(z,m) for m in methods])))<2e-13
            samples.append(st)
        data=[np.array(q) for q in zip(*samples)]
        answer=finite(data,True)
        jk=jack(np.array([finite([np.delete(x,i,axis=0) for x in data]) for i in range(n)]))
        for i,m in enumerate(methods):
            r=dict(study=e,stage=label,n=n,method=m)
            for j,name in enumerate(['archiveRisk','riskSquared','mse','disagreement','mseGap','disagreementGap','excessGap']):
                r[name]=answer[j,i];r[name+'_jk']=jk[j,i]
            records.append(r)
 df=pd.DataFrame(records);persist(df,'archive_estimates')
 print(df.query('stage=="finite" and method in ["sign_split","sign_averaged","raw"]')[['study','method','archiveRisk','mseGap','mseGap_jk','disagreementGap']].to_string(index=False))
if __name__=='__main__':
 if sys.argv[1]=='lock':init()
 elif sys.argv[1]=='run':
    check('plan/Analysis.sha256');check('plan/Finite.sha256')
    print(stamp(),'finite archive auxiliary audit')
    fit_more(int(sys.argv[2]));evaluate()
    check('plan/Finite.sha256')
 else:evaluate()
