"""Additional on-treatment study. See residual_lock/Design.md."""
from run59 import *
import shutil
e='132195';a='145092'
def prepare():
    for f in P('residual/inputs').glob('*132195*'):
        d=P('psoriasis/inputs')/f.name
        if not d.exists():shutil.copyfile(f,d)
        assert sha(d)==sha(f)
    assert n_d(e)==[23,39376]
def blocks():
    for j,(u,v) in enumerate(zip(perms(e),perms(a)),1):
        yield j,dict(aux=u[:6],A=u[6:12],B=u[12:18],full=u[6:18]),v[:6]
def setdomain(remote):
    if remote:REMOTE[e]=a
    else:REMOTE.pop(e,None)
    domain.cache_clear()
def library(remote,z,v):
    setdomain(remote)
    ix=v if remote else z['aux']
    f=features(e,ix,key(a if remote else e,ix))
    q={m:{k:predict(k,pars,f,m) for k in MODELS} for m in [6,12]}
    for p in q.values():
        p['Median']=np.median([p[k] for k in ('QL','QLPlus','BlindFit')],axis=0)
        p['Equal']=(p['MainCal']+p['GeneCal'])/2
    return q
def fitpart(roles,name):
    jobs=[]
    path,mask=inputs(e)
    for j,z,v in blocks():
        for r in roles:
            ix=z[r];file=tmp/(key(e,ix)+'.bin')
            if not file.exists():
                jobs.append(dict(study=e,mode='fit',path=path.as_posix(),mask=mask.as_posix(),ids=','.join(str(i+1) for i in ix),out=file.as_posix()))
    n=min(len(jobs),int(os.getenv('WORKERS','3')))
    ps=[]
    for i in range(n):
        f=tmp/(name+str(i)+'.tsv')
        pd.DataFrame(jobs[i::n]).to_csv(f,sep='\t',index=False)
        ps.append(subprocess.Popen(['Rscript','--vanilla','extended.R',str(f)],stdout=open(f.with_suffix('.log'),'w'),stderr=subprocess.STDOUT))
    assert [p.wait() for p in ps]==[0]*n
def lock(new=False):
    records=[];roles=[]
    for j,z,v in blocks():
        for r,ix in {**z,'remote':v}.items():
            roles.append(dict(assignment=j,role=r,key=key(a if r=='remote' else e,ix)))
        for rem in [False,True]:
            for m,q in library(rem,z,v).items():
                for k,p in q.items():records.append(dict(assignment=j,remote=int(rem),m=m,model=k,n=p.shape[1],digest=hashlib.sha256(np.array(p.round(9),dtype='<f8').tobytes()).hexdigest()))
    for f,rows0 in [('roles',roles),('predictions',records),('inputs',[dict(file=str(x),digest=sha(x)) for x in ['residual59.py','residual/prepare.py','run59.py','plan/coefficients.json','extended.R','model58.py','jobs.py','residual_lock/Design.md',*sorted(p.as_posix() for p in P('psoriasis/inputs').glob('*132195*'))]])]:
        fn=P('residual_lock')/(f+'.csv');s=tmp/('r_'+f+'.csv');save(rows0,s)
        if new and not fn.exists():fn.write_bytes(s.read_bytes())
        assert sha(fn)==sha(s),f
    print('Locked',len(records),set(x['n'] for x in records))
def evaluate_residual():
    scores=[];cost=[]
    cv=pd.read_csv('plan/calibration_cv.csv').query('m==12').groupby('method')[['brier','mae']].mean()
    for j,z,v in blocks():
        for rem in [False,True]:
            pp=library(rem,z,v);p=pp[12]
            calls={r:labels(SimpleNamespace(study=e,target=key(e,ix))) for r,ix in z.items()}
            for ep in ['QL','Effect','Voom']:
                q=dict(assignment=j,source='PSORT-R' if rem else 'local',endpoint=ep,genes=len(domain(e)[0]))
                w={}
                for r,ix in z.items():
                    y=calls[r][ep]
                    for k,u in pp[len(ix)].items():
                        b,t=costs(u,y);w[r,k]=[b,t]
                        scores.append(dict(**q,role=r,model=k,observed=y.mean(),forecast=u.mean(),brier=b,mae=t))
                for h,l in enumerate(['brier','mae']):
                    target=[w['full',k][h] for k in CAND]
                    rules={'AlwaysGene':0,'AlwaysMain':1,'Development':choose(cv.loc['MainCal',l]-cv.loc['GeneCal',l]),
                           'LowerRate':choose(p['MainCal'].mean()-p['GeneCal'].mean())}
                    for k in ['QL','QLPlus','BlindFit','Median']:
                        u1,u2=[(((p[u]-p[k])**2).mean() if h==0 else abs(p[u].mean(1)-p[k].mean(1)).mean()) for u in CAND]
                        rules['Proxy'+k]=choose(u2-u1)
                    rules['guide6' if rem else 'aux']=choose(w['aux','MainCal'][h]-w['aux','GeneCal'][h])
                    for k,u in rules.items():cost.append(dict(**q,loss=l,rule=k,main=u,value=target[u],regret=target[u]-min(target)))
    save(scores,'results/residual_scores.csv');save(cost,'results/residual_choices.csv')
if __name__=='__main__':
    prepare()
    s=sys.argv[1]
    if s=='aux':fitpart(['aux'],'raux')
    elif s=='lock':lock(True)
    elif s=='test':lock();fitpart(['A','B','full'],'rout')
    elif s=='score':lock();evaluate_residual()
    else:raise ValueError(s)
