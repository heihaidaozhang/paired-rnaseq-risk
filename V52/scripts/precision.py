"""Exploratory Monte Carlo precision replication on 128 new archive assignments.
The three sets of assignments are always separate. See plan/Precision.md.
"""
from score import *
from compute import fits
from seal import stamp,seal,check
from jobs51 import write
import finite as original
from itertools import permutations
records=original.eligible
stages={'main':8,'finite':32,'precise':128}
names=['archiveRisk','riskSquared','mse','disagreement','mseGap','disagreementGap','excessGap','reference',
       'refMeanError','directMinusRule','dependence','location']
def lock():
 assert not any(P('fit').glob('precise*')) and not P('plan/Precision.sha256').exists()
 items=[P(x) for x in ['plan/Precision.md','plan/Precision.utc','plan/Finite.sha256','plan/PanelAudit.sha256',
             'scripts/precision.py','scripts/finite.py','scripts/score.py','refit51.R']]
 for e in records:
    r=P('ext/precise'+e+'.txt');assert not r.exists()
    n=int(P(f'ext/{e}.cfg').read_text().split()[2])
    D=np.load(f'work/design{e}.npz')['D'];left=np.setdiff1d(np.arange(n),D)
    g=np.random.default_rng([52,int(e),128,3])
    jobs=[]
    for j in range(128):
        rows=g.permutation(left)[:96].reshape(8,12)
        assert len(np.unique(np.r_[D,rows.ravel()]))==108
        for i,a in enumerate(rows):
            jobs.extend([(f'{j}P{i}',np.r_[D,a[:6]]),(f'{j}Y{i}',a)])
    write('precise',e,jobs)
    assert len(r.read_text().splitlines())==2048
    items.extend([r,P('work/design'+e+'.npz'),P('ext/'+e+'.cfg'),P('exclude'+e+'.txt')])
 P('plan/Precision.utc').write_text(stamp())
 seal(items,'plan/Precision.sha256')
def refit(e,w):
 assert e in records
 check('plan/Precision.sha256')
 fits('precise',e,w,'q')
 rows=[]
 d=fit(e,'main','0D')
 for j in range(128):
    a,b=readblocks(e,'precise',j)
    r=eval_block(e,'precise',j,d,a,b,.05,.05)[0]
    assert r['rows']>0
    rows.append(r)
 t=pd.DataFrame(rows);persist(t,'precise'+e)
 fields=['study','stage','draw','alpha','beta','rows']+[a+str(k) for a in 'py' for k in range(8)]
 t[fields].to_csv(f'replay/precise{e}.csv',index=False,lineterminator='\n',float_format='%.17g')
 check('plan/Precision.sha256')
def moments(row):
 p,y=[np.array([getattr(row,c+str(k)) for k in range(8)]) for c in 'py']
 a,b,v,W=original.stats(p,y)
 assert np.max(abs(W[:,2]-np.array([getattr(row,m) for m in original.methods])))<2e-13
 raw,var,_=budget.subset(p,y,budget.sets(8,2))
 return a,b,v,W,(raw-var).mean()
def decomposition(data,verify=False):
 p,y,v,W,h=data;n=len(h)
 base=original.finite(data[:4])
 diff=W[:,[0],0]-W[:,:,0]
 # The squared-loss difference recovers the aligned product of an estimate and H.
 joint=((W[:,:,2]-W[:,[0],2])-(W[:,:,1]-W[:,[0],1]))/2
 k=(v[:,None]+v[None,:])/2-p[:,None]*y-y[:,None]*p+y[:,None]*y
 np.fill_diagonal(k,0.)
 dh=(diff*((h.sum()-h)/(n-1))[:,None]).mean(0)
 dr=(diff*((k.sum()-2*k.sum(1))/((n-1)*(n-2)))[:,None]).mean(0)
 dep=2*(joint.mean(0)-dh)
 shift=2*(dh-dr)
 assert np.max(abs(dep+shift-base[6]))<2e-12
 if verify:
    # Direct sample of all ordered tuples on a small diagnostic subset only.
    i,j=np.array(list(permutations(range(n),2))).T
    assert np.max(abs((diff[i]*h[j,None]).mean(0)-dh))<2e-13
    i,j,l=np.array(list(permutations(range(n),3))).T
    assert np.max(abs((diff[i]*k[j,l,None]).mean(0)-dr))<2e-13
 return np.row_stack([base,np.full(len(original.methods),h.mean()),h.mean()-base[0],diff.mean(0),dep,shift])
def evaluate(labels=None):
 rows=[]
 earlier=pd.read_csv('results/archive_estimates.csv',float_precision='round_trip')
 for e in records:
    for label,n in stages.items():
       if labels is not None and label not in labels:continue
       src=pd.read_csv(f'results/{label}{e}.csv',float_precision='round_trip')
       df=src.query('alpha==.05 and beta==.05')
       assert len(df)==n and len(set(df.rows))==1 and df.rows.min()>0
       data=[np.array(q) for q in zip(*[moments(r) for r in df.itertuples()])]
       decomposition([q[:8] for q in data],True)
       ans=decomposition(data)
       jk=original.jack(np.array([decomposition([np.delete(z,i,axis=0) for z in data]) for i in range(n)]))
       for i,m in enumerate(original.methods):
          r=dict(study=e,stage=label,n=n,method=m)
          for j,k in enumerate(names):
             r[k]=ans[j,i];r[k+'_jk']=jk[j,i]
          if n<128:
             prev=earlier[(earlier.study==int(e))&(earlier.method==m)&(earlier.stage==label)].iloc[0]
             assert max(abs(r[c]-prev[c]) for c in prev.keys() if c not in ['study','method','stage','n'])<2e-12
          def sign(x):return int(x>TOL)-int(x< -TOL)
          r['observedSign']=sign(float(r['disagreementGap']))
          r['targetSign']=sign(float(r['mseGap']))
          r['reversed']=r['observedSign']*r['targetSign']==-1
          rows.append(r)
 df=pd.DataFrame(rows)
 if labels is not None:return df
 assert len(df)==90
 out=[]
 for (e,m),a in df.groupby(['study','method'],sort=False):
    assert len(a)==3
    b,c=a.iloc[1],a.iloc[2]
    out.append(dict(study=e,method=m,flip8=bool(a.iloc[0].reversed),flip32=bool(b.reversed),flip128=bool(c.reversed),
         repeated=bool(b.reversed and c.reversed and b.observedSign==c.observedSign)))
 persist(df,'precision');persist(pd.DataFrame(out),'precision_flips')
 print(df[(df.stage=='precise')&df.method.isin(['sign_split','sign_averaged','raw'])][['study','method','mseGap','mseGap_jk','disagreementGap','dependence','location']].to_string(index=False))
if __name__=='__main__':
 if sys.argv[1]=='lock':lock()
 elif sys.argv[1]=='run':
    for e in sys.argv[3:] or records:refit(e,int(sys.argv[2]))
    if len(sys.argv)==3:evaluate()
 elif sys.argv[1]=='test':print(evaluate(['main','finite']).shape)
 else:evaluate()