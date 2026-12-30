"""Fixed candidate comparison. Steps: historical, aux, lock, test, score."""
from model58 import *
from types import SimpleNamespace
H=['197056','268958','145092','287022']
NEW='145091'
MODELS=['GeneCal','MainCal','Gene','Main','QL','QLPlus','VoomPlus','BlindFit','History']
CAND=MODELS[:2]
eps=1e-10
pars=json.loads(P('plan/coefficients.json').read_text())
def assignments(e):
    u=perms(e)
    if e==NEW:u+=[u[0][30:60]]
    for j,t in enumerate(u,1):
        assert len(set(t[:30]))==30
        yield j,dict(aux=t[:6],A=t[6:12],B=t[12:18],full=t[6:18],guide6=t[18:24],guide12=t[18:30])
def key(e,a):
    ids=','.join(str(i+1) for i in a)
    return hashlib.sha256((e+'_fit_'+ids).encode()).hexdigest()[:24]
def tasks(es,roles):
    out=[]
    for e in es:
        path,mask=inputs(e)
        for j,groups in assignments(e):
            for r,ix in groups.items():
                if r not in roles:continue
                k=key(e,ix)
                out.append(dict(study=e,mode='fit',path=path.as_posix(),mask=mask.as_posix(),ids=','.join(str(i+1) for i in ix),out='private/'+k+'.bin'))
    assert len({q['out'] for q in out})==len(out)
    return out
def fit(es,roles,name):
    jobs=[x for x in tasks(es,roles) if not P(x['out']).exists()]
    n=min(len(jobs),int(os.getenv('WORKERS','3')))
    print(name,'remaining',len(jobs),'workers',n,flush=True)
    if not jobs:return
    assert n>=1
    procs=[]
    for i in range(n):
        w=tmp/(name+str(i))
        pd.DataFrame(jobs[i::n]).to_csv(w.with_suffix('.tsv'),sep='\t',index=False)
        procs.append(subprocess.Popen(['Rscript','--vanilla','extended.R',str(w.with_suffix('.tsv'))],stdout=open(w.with_suffix('.log'),'w'),stderr=subprocess.STDOUT))
    assert [p.wait() for p in procs]==[0]*n
def forecast(e,ix):
    f=features(e,ix,key(e,ix))
    out={}
    for m in [6,12]:
        pred={k:predict(k,pars,f,m) for k in MODELS}
        pred['Equal']=(pred['GeneCal']+pred['MainCal'])/2
        pred['Median']=np.median([pred[k] for k in ('QL','QLPlus','BlindFit')],axis=0)
        out[m]=pred
    return out
def pin(new=True):
    e=NEW
    records=[]
    roles=[]
    for j,groups in assignments(e):
        for r,ix in groups.items():roles.append(dict(study=e,assignment=j,role=r,m=len(ix),key=key(e,ix)))
        for m,lib in forecast(e,groups['aux']).items():
            for k,Pm in lib.items():
                records.append(dict(study=e,assignment=j,m=m,model=k,genes=Pm.shape[1],sha256=hashlib.sha256(np.array(Pm.round(9),dtype='<f8').tobytes()).hexdigest()))
    fs=['plan/Protocol.md','plan/coefficients.json','plan/calibration_cv.csv','model58.py','jobs.py','extended.R','run59.py','psoriasis/prepare.py']
    fs+=[(inputs(e)[0]/(e+s)).as_posix() for s in ['.bin','.cfg','.npy']]+[inputs(e)[1].as_posix()]
    for fn,x in [('roles',roles),('predictions',records),('inputs',[dict(file=f,sha256=sha(f)) for f in fs])]:
        f=P('freeze')/(fn+'.csv')
        t=tmp/('verify_'+fn+'.csv')
        save(x,t)
        if new and not f.exists():f.write_bytes(t.read_bytes())
        assert sha(f)==sha(t),fn
    print('prediction records',len(records),sha('freeze/predictions.csv'),flush=True)
def costs(p,y):
    return np.array([((p-y)**2).mean(),abs(p.mean(1)-y.mean()).mean()])
def choose(delta):
    return int(delta < -eps)
def evaluate(es):
    scores=[];choices=[];moves=[]
    cv=pd.read_csv('plan/calibration_cv.csv').query('m==12').groupby('method')[['brier','mae']].mean()
    for e in es:
        for j,groups in assignments(e):
            pp=forecast(e,groups['aux'])
            y={r:labels(SimpleNamespace(study=e,target=key(e,ix))) for r,ix in groups.items()}
            p12=pp[12]
            f=dict(study=e,assignment=j)
            for ep in ('QL','Effect','Voom'):
                vals={}
                for r,ix in groups.items():
                    for k,p in pp[len(ix)].items():
                        val=costs(p,y[r][ep]);vals[r,k]=val
                        scores.append(dict(**f,endpoint=ep,role=r,model=k,m=len(ix),observed=y[r][ep].mean(),forecast=p.mean(),brier=val[0],mae=val[1]))
                for u,v in [('Gene','Main'),('GeneCal','MainCal')]:
                    d6=((vals['A',v]-vals['A',u])+(vals['B',v]-vals['B',u]))/2
                    d12=vals['full',v]-vals['full',u]
                    a,b=[np.where(abs(z)<=eps,0,np.sign(z)) for z in (d6,d12)]
                    m=a*b<0
                    moves.append(dict(**f,endpoint=ep,model=v,db6=d6[0],da6=d6[1],db12=d12[0],da12=d12[1],
                        B=int(m[0]),A=int(m[1]),either=int(m.any()),both=int(m.all()),forward=int((a==1).all() and (b==-1).all()),reverse=int((a==-1).all() and (b==1).all())))
                for h,metric in enumerate(['brier','mae']):
                    target=np.array([vals['full',k][h] for k in CAND])
                    d=target[1]-target[0]
                    rules={'AlwaysGene':(0,0),'AlwaysMain':(1,0),'Development':(choose(cv.loc['MainCal',metric]-cv.loc['GeneCal',metric]),0),
                           'LowerRate':(choose(p12['MainCal'].mean()-p12['GeneCal'].mean()),0)}
                    for k in ['QL','QLPlus','BlindFit','Median']:
                        a,b=[costs(p12[u],p12[k])[h] for u in CAND]
                        rules['Proxy'+k]=(choose(b-a),0)
                    for r,n in [('aux',0),('guide6',6),('guide12',12)]:
                        rules[r]=(choose(vals[r,'MainCal'][h]-vals[r,'GeneCal'][h]),n)
                        if n:rules[r+'Raw']=(choose(vals[r,'Main'][h]-vals[r,'Gene'][h]),n)
                    disagree=len({rules['Proxy'+k][0] for k in ['QL','QLPlus','BlindFit']})>1
                    rules['Selective']=rules['guide6'] if disagree else rules['ProxyMedian']
                    for k,(a,n) in rules.items():
                        choices.append(dict(**f,endpoint=ep,loss=metric,rule=k,main=a,extra=n,margin=d,value=target[a],
                            regret=target[a]-min(target),wrong=int(target[a]-min(target)>eps)))
    for name,x in [('scores',scores),('choices',choices),('stability',moves)]:save(x,'results/'+name+'.csv')
if __name__=='__main__':
    step=sys.argv[1]
    allroles=['A','B','full','guide6','guide12']
    if step=='historical':fit(H,allroles+['aux'],'hist')
    elif step=='aux':fit([NEW],['aux'],'newaux')
    elif step=='lock':pin()
    elif step=='test':pin(False);fit([NEW],allroles,'newout')
    elif step=='score':pin(False);evaluate(H+[NEW])
    else:raise ValueError(step)
