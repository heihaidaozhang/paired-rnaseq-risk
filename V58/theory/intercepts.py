"""Score reuse on a fixed interval of log-odds shifts. No outcome model is fitted."""
from pathlib import Path
from argparse import ArgumentParser
import os
for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import sys, csv, json
import numpy as np
from scipy.special import expit, logit

HERE=Path(__file__).resolve().parent
LEVELS=np.arange(-80,81)/40
STEPS=(2.,1.,.5,.25)
ZERO=80
QUANTUM=1e-6
EPS=1e-12

def inputs(root):
    """Reconstruct Gene and check its digest, role and absolute scores before use."""
    sys.path.insert(0,str(root/'audit'))
    import check57 as ck
    import external57 as ex
    assert ck.ROOT.resolve()==root
    ck.init()
    for es,maker,reg,out,base in [(ck.PREV,ck.history,'plan','results',root/'private'),
                                  (ex.N,ex.case,'external','additional',root/'private/new')]:
        target=root/out/'scores.csv'
        if not target.exists():target=root/'expected'/out/'scores.csv'
        ref={r['study']:r for r in ck.rows(target) if r['assignment']=='1' and r['method']=='Gene' and r['role']=='full'}
        signs={r['study']:r['digest'] for r in ck.rows(root/reg/'predictions.csv')
               if r['assignment']=='1' and r['method']=='Gene'}
        roles={r['study']:r['roles'] for r in ck.rows(root/reg/'assignments.csv') if r['assignment']=='1'}
        for e in es:
            C,ids,loc,mask,seq,predict,_=maker(e)
            role=seq[0]
            assert ck.digest(np.asarray(role,dtype='<i4').tobytes())==roles[e]
            p=predict(role)[0]['Gene']
            assert ck.digest(np.ascontiguousarray(p.round(10),dtype='<f8').tobytes())==signs[e]
            fit,_=ck.fitted(C,role[6:],mask,base/(e+'_1.bin'))
            y=dict(ck.events(fit,loc,ids))['QL'][2]
            assert p.shape==(14,len(y)) and np.all((0<p)&(p<1))
            b=((p-y)**2).mean()
            a=np.abs((p-y).mean(1)).mean()
            assert int(y.sum())==int(ref[e]['count']) and len(y)==int(ref[e]['n'])
            assert abs(b-float(ref[e]['brier']))<1e-10 and abs(a-float(ref[e]['mae']))<1e-10
            yield e,p,y

def public_terms(p):
    """No labels. Terms for Brier and absolute rate contrasts with zero shift."""
    score=logit(p)
    vectors=[]; totals=[]; constants=[]
    for a in LEVELS:
        q=expit(score+a)
        vectors.append((q-p).mean(axis=0))
        constants.append((q*q-p*p).mean())
        totals.append(q.mean(1))
    return np.array(vectors),np.array(constants),np.array(totals)

def exclusive_values(p):
    """Sufficient count for independent rows of the distinct-odds incidence matrix."""
    x,inv=np.unique(p.T.reshape(-1),return_inverse=True)
    lo=np.full(len(x),p.shape[1],dtype=int)
    hi=np.full(len(x),-1,dtype=int)
    ids=np.repeat(np.arange(p.shape[1]),len(p))
    np.minimum.at(lo,inv,ids);np.maximum.at(hi,inv,ids)
    return int(len(np.unique(lo[lo==hi])))

def report_terms(D,y,step):
    """Data-holder computation. The zero contrast is identically zero."""
    v=y if 2*y.sum()<=len(y) else 1-y
    ix=np.arange(0,len(LEVELS),int(step*40))
    assert ZERO in ix and ix[-1]==len(LEVELS)-1
    return {int(i):int(np.rint((D[i]@v/len(y))/QUANTUM)) for i in ix if i!=ZERO}

def cubic_rule(knots,values,k,n):
    """Post hoc four-knot sensitivity. Same rounded inputs as the linear rule."""
    node=LEVELS[knots]
    gap=node[1]-node[0]
    assert len(node)>=4 and np.allclose(np.diff(node),gap)
    start=np.clip(np.searchsorted(node,LEVELS,side='right')-2,0,len(node)-4)
    z=node[start[:,None]+np.arange(4)]
    w=np.ones_like(z)
    for j in range(4):
        for r in range(4):
            if r!=j:w[:,j]*=(LEVELS-z[:,r])/(z[:,j]-z[:,r])
    assert np.allclose(w.sum(1),1.)
    predicted=(w*np.asarray(values)[start[:,None]+np.arange(4)]).sum(1)
    term=np.prod(abs(LEVELS[:,None]-z),axis=1)*min(k,n-k)/n/(36*np.sqrt(3))
    guard=QUANTUM*abs(w).sum(1)
    return predicted,term+guard

def recover(public,k,terms,cubic=False):
    """Analyst computation. There is no access to labels in this function."""
    D,c,means=public
    n=D.shape[1]
    a=np.abs(means-k/n).mean(1)
    if terms:
        knots=np.array(sorted([ZERO,*terms]))
        values=[terms.get(i,0)*QUANTUM for i in knots]
        g=np.interp(LEVELS,LEVELS[knots],values)
        left=np.maximum(0,knots.searchsorted(np.arange(len(D)),side='right')-1)
        right=np.minimum(len(knots)-1,left+1)
        distances=(LEVELS-LEVELS[knots[left]])*(LEVELS[knots[right]]-LEVELS)
        bound=np.sqrt(3)/18*distances*min(k,n-k)/n+QUANTUM
        if cubic:g,bound=cubic_rule(knots,values,k,n)
        if 2*k>n:g=D.mean(axis=1)-g
        bound[ZERO]=0.
    else:
        s=np.sort(D,axis=1)
        lower=s[:,:k].sum(1)/n
        upper=s[:,n-k:].sum(1)/n
        g=.5*(lower+upper)
        bound=upper-lower
    return c-2*g,a-a[ZERO],bound

def summarize_choice(estimate,truth,radius,weight):
    winner=int(np.argmin(estimate))
    best=int(np.argmin(truth))
    order=np.arange(len(estimate))!=winner
    margin=(estimate[order]-radius[order]).min()-(estimate[winner]+radius[winner])
    limit=max(0.,-float(margin))
    regret=float(truth[winner]-truth[best])
    assert regret>=-EPS and regret<=limit+EPS and limit<=2*radius.max()+EPS
    correct=regret<=EPS
    assert not (margin>EPS and not correct)
    return dict(weight_B=weight,choice=float(LEVELS[winner]),best=float(LEVELS[best]),
                certified=int(margin>EPS),optimal=int(correct),regret=regret,regret_cap=limit)

def evaluate(e,p,y):
    n=len(y); k=int(y.sum())
    public=public_terms(p)
    D,c,t=public
    # Reference values use direct residuals at all 161 shifts.
    losses=[]
    logits=logit(p)
    for a in LEVELS:
        residual=expit(logits+a)-y
        losses.append([np.square(residual).mean(),np.abs(residual.mean(1)).mean()])
    b,a=(np.array(losses)-losses[ZERO]).T
    assert np.max(abs(c-2*(D@y)/n-b))<EPS
    private=exclusive_values(p)
    rows=[]; released=[]; checks=[]; extra=[]
    # Public forecast-only offset for independent grid replay after the class is selected by k.
    offset=c if 2*k<=n else c-2*D.mean(1)
    for step in (0.,*STEPS):
        terms=report_terms(D,y,step) if step else {}
        for i,u in terms.items():
            released.append(dict(study=e,n=n,k=k,step=step,shift=float(LEVELS[i]),units=u))
        bh,ah,bound=recover(public,k,terms)
        err=abs(bh-b)
        assert np.max(err-bound)<EPS and np.max(abs(ah-a))<EPS
        rhs=np.sqrt(3)/72*step**2*min(k,n-k)/n+QUANTUM if step else float(bound.max())
        assert bound.max()<=rhs+EPS
        meta=dict(study=e,n=n,k=k,exclusive_genes=private,step=step,extra=len(terms),
                  worst_error=float(err.max()),max_bound=rhs,rate_error=float(np.max(abs(ah-a))))
        for w in [1.,.5]:
            choice=summarize_choice(w*bh+(1-w)*ah,w*b+(1-w)*a,w*bound,w)
            rows.append({**meta,**choice})
        if step==.5:
            hc,ac,rc=recover(public,k,terms,cubic=True)
            assert np.max(abs(hc-b)-rc)<EPS and np.max(abs(ac-a))<EPS
            extra.append({**meta,'worst_error':float(np.max(abs(hc-b))),
                          'max_bound':float(rc.max()),**summarize_choice(hc,b,rc,1.)})
            for idx,u in enumerate(LEVELS):
                checks.append(dict(study=e,shift=float(u),offset=offset[idx],exact_b=b[idx],approx_b=bh[idx],
                                   bound=bound[idx],exact_a=a[idx],approx_a=ah[idx],
                                   cubic_b=hc[idx],cubic_bound=rc[idx]))
    return rows,released,checks,extra

def summarize(records):
    grouped=[]
    for h in [0.,*STEPS]:
        for w in [1.,.5]:
            part=[r for r in records if r['step']==h and r['weight_B']==w]
            assert len(part)==12
            grouped.append(dict(step=h,weight_B=w,extra=part[0]['extra'],
                                optimal=sum(r['optimal'] for r in part),
                                certified=sum(r['certified'] for r in part),
                                max_regret=max(r['regret'] for r in part),
                                mean_regret=float(np.mean([r['regret'] for r in part])),
                                worst_error=max(r['worst_error'] for r in part),
                                max_bound=max(r['max_bound'] for r in part),
                                max_rate_error=max(r['rate_error'] for r in part)))
    return grouped

def save(path,data):
    with path.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator='\n')
        w.writeheader()
        for r in data:w.writerow({k:format(v,'.14g') if isinstance(v,(float,np.floating)) else v for k,v in r.items()})

def locate(folder):
    if folder:return Path(folder).expanduser().resolve()
    for t in (HERE.parent/'upstream/V57',HERE.parents[1]/'Panel验证规模V57'):
        if (t/'audit/check57.py').is_file():return t.resolve()
    raise FileNotFoundError('Use --v57 with a completed V57 workspace retaining the R fit binaries.')

def main():
    if not __debug__:raise RuntimeError('Use Python without -O')
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('--v57',default=os.getenv('V57'))
    ap.add_argument('--out',type=Path,default=HERE/'benchmark')
    o=ap.parse_args()
    rows=[]; terms=[]; checks=[]; extra=[]
    for e,p,y in inputs(locate(o.v57)):
        a,b,c,d=evaluate(e,p,y)
        rows.extend(a);terms.extend(b);checks.extend(c);extra.extend(d)
    stats=summarize(rows)
    o.out.mkdir(parents=True,exist_ok=True)
    for name,data in [('choices',rows),('statistics',terms),('curves',checks),('summary',stats),('posthoc',extra)]:
        save(o.out/(name+'.csv'),data)
    print(json.dumps([r for r in stats if r['step']==.5],indent=2))

if __name__=='__main__':main()
