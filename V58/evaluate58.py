"""Compute paired losses, risk decisions and summaries. Analyze locked models without replacement."""
from model58 import *
EPS=1e-10
def choices(m,ds):
    if m>12:return ['Gene','Main','GeneSize','MainSize']
    return PRIMARY+(SHORT if ds and m in [6,12] else [])
def getix(e,j,role):
    if j>12:return perms(e)[0][(j-12)*18:(j-12)*18+6]
    a=perms(REMOTE.get(e,e))[j-1][:6].copy()
    if role.startswith('swap') and int(role[4:-1])<6:
        a[int(role[4:-1])]=perms(e)[0][18]
    return a
def calc(p,Y):
    pp=(p*p).mean();u=p.mean(0);r=p.mean(1)
    for name,y in Y.items():
        yield name,dict(observed=y.mean(),forecast=r.mean(),brier=pp+y.mean()-2*(u@y)/len(y),mae=abs(r-y.mean()).mean(),bias=r.mean()-y.mean())
def lowrank(ps,y,info):
    # SVD directions and coefficients depend only on the forecasts.
    n=len(y);k=int(sum(y))
    preds=np.array([x.mean(0) for x in ps])
    d=preds[1:]-preds[0];dc=d-d.mean(1,keepdims=True)
    ss=np.array([(u*u).mean() for u in ps])
    c=ss[1:]-ss[0]-2*d.mean(1)*k/n
    true=np.r_[0.,c-2*(dc@y)/n]
    U,S,V=np.linalg.svd(dc,full_matrices=False)
    assert abs(c-2*(dc@y)/n-(ss[1:]-ss[0]-2*d@y/n)).max()<1e-10
    for r in [0,1,2,4,8,len(d)]:
        D=U[:,:r]*S[:r]
        residual=np.sort(dc-D@V[:r],axis=1)
        lo=residual[:,:k].sum(1);hi=residual[:,n-k:].sum(1)
        z=np.r_[0.,c-2*D@(V[:r]@y)/n-(lo+hi)/n]
        width=np.r_[0.,(hi-lo)/n]
        assert np.max(abs(z-true)-width)<1e-10
        i=np.argmin(z)
        certified=int(z[i]+width[i]<np.delete(z-width,i).min()-EPS)
        regret=true[i]-true.min()
        assert not certified or regret<EPS
        yield dict(**info,directions=r,rank=int((S>1e-9).sum()),max_error=abs(z-true).max(),max_bound=width.max(),regret=regret,wrong=int(regret>EPS),certified=certified)
def score(plan='plan',out='results',freeze=False,subset=None):
    pars=json.loads(P('results/coefficients.json').read_text())
    results=[];sv=[];digests=[];last=None
    for row in rows(plan):
        e=row.study;j=row.assignment;m=row.m;role=row.role
        if e in DEV or (subset and e not in subset):continue
        if last!=(e,row.aux,row.ds):
            a=getix(e,j,role)
            f=features(e,a,row.aux,row.ds);last=(e,row.aux,row.ds)
        info=dict(study=e,assignment=j,role=role,m=m)
        qq={k:predict(k,pars,f,m) for k in choices(m,row.ds!='-')}
        if plan!='plan':
            for k,p in qq.items():
                digests.append(dict(**info,model=k,sha256=hashlib.sha256(np.array(p.round(9),dtype='<f8').tobytes()).hexdigest()))
        if freeze:continue
        Y=labels(row)
        if role in ['A','B','full'] and j<=12:
            sv.extend(lowrank([qq[n] for n in PRIMARY],Y['QL'],info))
        for k,p in qq.items():
            for name,w in calc(p,Y):
                if name!='QL' and (k not in ['Gene','Main','GeneCal','MainCal','MainFit','BlindFit'] or role not in ['A','B','full']):continue
                results.append(dict(**info,model=k,endpoint=name,**w))
    if plan!='plan':
        fn=plan+'/predictions.csv'
        if freeze:save(digests,fn);return
        save(digests,tmp/'predcheck.csv')
        assert sha(fn)==sha(tmp/'predcheck.csv')
    save(results,out+'/scores.csv');save(sv,out+'/information.csv')
def label(b,a):
    if max(b,a)<-EPS:return -1
    if min(b,a)>EPS:return 1
    return 0
def summarize(out='results'):
    t=pd.read_csv(out+'/scores.csv')
    cv=pd.read_csv('results/calibration_cv.csv').query('m==12').groupby('method')[['brier','mae']].mean()
    records=[];decision=[]
    core=t[t.role.isin(['A','B','full'])]
    pairs=[('Gene','Main'),('GeneShift','MainShift'),('GeneCal','MainCal'),('GeneSize','MainSize'),('GeneFit','MainFit'),('BlindFit','MainFit'),('GeneFit','BlindFit')]
    for (e,j,ep),z in core.groupby(['study','assignment','endpoint'],sort=False):
        w=z.set_index(['model','role'])
        for ref,k in pairs:
            if (ref,'full') not in w.index or (k,'full') not in w.index:continue
            a=w.loc[k][['brier','mae']]-w.loc[ref][['brier','mae']]
            h=a.loc[['A','B']].mean();f=a.loc['full']
            old=label(*h);now=label(*f)
            records.append(dict(study=e,assignment=j,endpoint=ep,reference=ref,model=k,
                db6=h.brier,db12=f.brier,da6=h.mae,da12=f.mae,
                dbA=a.loc['A','brier'],dbB=a.loc['B','brier'],daA=a.loc['A','mae'],daB=a.loc['B','mae'],
                forward=int(old==1 and now==-1),reverse=int(old==-1 and now==1),both_halves=int(old*now==-1 and all(label(*a.loc[i])==old for i in ['A','B']))))
            if ep=='QL' and k=='MainCal':
                for loss in ['brier','mae']:
                    full=f[loss]
                    for rule,delta in [('halves',h[loss]),('single_A',a.loc['A',loss]),('single_B',a.loc['B',loss]),('development',cv.loc[k,loss]-cv.loc[ref,loss])]:
                        chosen=k if delta< -EPS else ref
                        regret=max(0.,full if chosen==k else -full)
                        decision.append(dict(study=e,assignment=j,loss=loss,rule=rule,chosen=chosen,regret=regret,wrong=int(regret>EPS)))
    save(records,out+'/contrasts.csv');save(decision,out+'/decisions.csv')
    z=pd.DataFrame(records)
    summaries=[]
    for (e,ep,k,r),x in z.groupby(['study','endpoint','model','reference']):
        for typ,v in [('first',x[x.assignment==1]),('repeat',x[x.assignment<=12]),('disjoint',x[(x.assignment==1)|(x.assignment>12)])]:
            b=v.mean(numeric_only=True)
            summaries.append(dict(study=e,endpoint=ep,model=k,reference=r,scope=typ,N=len(v),
              db6=b.db6,da6=b.da6,db12=b.db12,da12=b.da12,forward=v.forward.sum(),reverse=v.reverse.sum(),both_halves=v.both_halves.sum(),
              avg_forward=int(label(b.db6,b.da6)==1 and label(b.db12,b.da12)==-1),avg_reverse=int(label(b.db6,b.da6)==-1 and label(b.db12,b.da12)==1)))
    save(summaries,out+'/summary.csv')
    sensitivity=[]
    for e in t[t.role.str.startswith('swap')].study.unique():
        s=t[(t.study==e)&(t.assignment==1)&(t.endpoint=='QL')&t.model.isin(['GeneCal','MainCal'])]
        for i in range(-1,18):
            z={}
            for role in ['A','B','full']:
                nm='swap'+str(i)+role
                w=s[s.role==(nm if nm in s.role.values else role)].set_index('model')
                z[role]=(w.loc['MainCal',['brier','mae']]-w.loc['GeneCal',['brier','mae']]).values.astype(float)
            h=(z['A']+z['B'])/2;f=z['full']
            sensitivity.append(dict(study=e,position=i,db6=h[0],da6=h[1],db12=f[0],da12=f[1],switch=int(label(*h)*label(*f)==-1)))
    if sensitivity:save(sensitivity,out+'/substitutions.csv')
    if out=='results':
        for folder in ['results','additional']:
            f=v57/folder/'scores.csv'
            if not f.exists():f=v57/'expected'/folder/'scores.csv'
            y=pd.read_csv(f).query('assignment<=12 and method in ["Gene","Main"]').rename(columns={'method':'model'})
            p=core[core.endpoint=='QL'].merge(y,on=['study','assignment','model','role'],validate='one_to_one')
            assert len(p)==len(y) and len(y)>0
            for k in ['brier','mae','observed','forecast']:
                assert max(abs(p[k+'_x']-p[k+'_y']))<1e-10,k
            print('Recovered V57',folder,len(p),flush=True)
if __name__=='__main__':
    score();summarize()
