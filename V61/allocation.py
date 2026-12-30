"""Exact finite allocation audit. Units are loss fractions throughout."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from scipy.sparse import csr_matrix

ARMS = ['PSORT-D','PSORT-R','ARROW','ESPRIT','GSE132195']
STUDIES = ['PSORT','ARROW','ESPRIT','GSE132195']
C = ['Main','MainCal','QLPlus']
N = 12
EPS = 1e-10

def read(root):
    d = pd.read_csv(root/'scores.csv')
    r = pd.read_csv(root/'residual_scores.csv')
    r = r[r.source.eq('local')].copy()
    r['study'] = 132195
    rows = pd.concat([d,r],ignore_index=True)
    rows = rows[rows.role.eq('full') & rows.assignment.between(1,N)]
    return rows.set_index(['endpoint','study','assignment','model'])[['brier','mae']]

def cube(rows,endpoint):
    ix = pd.MultiIndex.from_product([[endpoint],[145091,145092,197056,268958,132195],range(1,N+1),C+['VoomPlus']])
    x = rows.reindex(ix).to_numpy().reshape(5,N,4,2)
    assert np.isfinite(x).all() and x.min()>=0 and x.max()<=1
    return x[:,:,:3]-x[:,:,3:]

def emit(out,name,rows):
    pd.DataFrame(rows).to_csv(out/(name+'.csv'),index=False,float_format='%.15g',lineterminator='\n')

def cov(x):
    u = x-x.mean(axis=0)
    return np.stack([np.mean(u[:, :,0]**2,axis=0),np.mean(u[:,:,1]**2,axis=0),np.mean(u[:,:,0]*u[:,:,1],axis=0)],axis=1)

def tables(data,out):
    counts=[];variances=[];events={}
    for ep in ['QL','Effect','Voom']:
        g=cube(data,ep)
        for omit in ['none']+STUDIES:
            # Enumerate only active dimensions when omitting a study.
            selected=[i for i,s in enumerate([STUDIES[0]]+STUDIES) if s!=omit]
            idx=np.indices([N]*len(selected),dtype=np.int16).reshape(len(selected),-1).T
            check=[g[k,idx[:,i]] for i,k in enumerate(selected)]
            if omit!='PSORT':check=[(check[0]+check[1])/2]+check[2:]
            mean=sum(check)/len(check)
            span=np.maximum.reduce(check)-np.minimum.reduce(check)
            if omit=='none':
                parts=[cov(q*w) for q,w in zip(g,[.125,.125,.25,.25,.25])]
                assert np.max(abs(sum(parts)-cov(mean)))<1e-12
                for name,vals in zip(ARMS+['PSORT','Total'],parts+[parts[0]+parts[1],sum(parts)]):
                    for c,(b,a,k) in zip(C,vals):
                        variances.append(dict(endpoint=ep,comparator=c,component=name,var_B=b,var_A=a,cov_BA=k))
            for rho in [0.,.025,.05,.10]:
                # For equal weights, rho <= 1/S permits shifting all mass
                # from one maximum to one minimum of each scalar contrast.
                assert rho <= 1/len(check)
                z=mean-rho*span
                for j,c in enumerate(C+['All']):
                    v=z[:,j,:] if j<3 else z.min(axis=1)
                    hit=v>EPS
                    joint=hit.all(axis=1)
                    rec=dict(endpoint=ep,omit=omit,rho=rho,comparator=c,n=len(v),
                             wins_B=hit[:,0].sum(),wins_A=hit[:,1].sum(),wins_both=joint.sum(),
                             frac_B=hit[:,0].mean(),frac_A=hit[:,1].mean(),frac_both=joint.mean(),
                             mean_B=v[:,0].mean(),mean_A=v[:,1].mean())
                    counts.append(rec)
                    if ep=='QL' and omit=='none' and rho==0:
                        events[c]=joint.copy()
                        print(rec,flush=True)
    emit(out,'allocations',counts);emit(out,'variance',variances)
    return events

def pack(tuples,mask,comparator,kind,prices,packing):
    """Maximise event mass over uniform marginal laws via fractional packing.
    Each feasible packing has an extension by the product of residual
    marginals divided by residual mass to the fourth power. A packing attaining
    the maximum admits no further positive event mass in such an extension.
    """
    ids=np.flatnonzero(mask)
    rng=np.random.default_rng(6129)
    edges=tuples[ids]+np.arange(5)*N
    # Solve a restricted fractional vertex cover. A dense sweep over every
    # event tuple certifies each final dual constraint.
    active=np.zeros(len(ids),bool)
    active[rng.choice(len(ids),min(450,len(ids)),replace=False)]=True
    opt={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9}
    for step in range(150):
        sub=edges[active]
        n=len(sub)
        M=csr_matrix((np.ones(5*n),sub.ravel(),np.arange(n+1)*5),shape=(n,5*N))
        dual=linprog(np.full(5*N,1/N),A_ub=-M,b_ub=-np.ones(n),method='highs',options=opt)
        assert dual.success,dual.message
        price=dual.x
        cover=price[edges].sum(1)
        if cover.min()>=1-1e-8:break
        bad=np.flatnonzero(cover<1-1e-8)
        active[bad[np.argmin(cover[bad])]]=True
        active[rng.choice(bad,min(300,len(bad)),replace=False)]=True
    else:raise AssertionError('incomplete separation')
    primal=linprog(-np.ones(n),A_ub=M.T,b_ub=np.full(5*N,1/N),method='highs',options=opt)
    assert primal.success,primal.message
    # Feasible lower and upper witnesses, evaluated over the full event.
    weights=np.maximum(primal.x,0)
    weights/=max(1.,N*(M.T@weights).max())
    price=np.maximum(price,0)
    price/=min(1.,price[edges].sum(1).min())
    mass=weights.sum();bound=price.sum()/N
    assert 0<=mass<=1+1e-9 and abs(mass-bound)<1e-8
    assert price[edges].sum(1).min()>1-1e-10
    assert (M.T@weights).max()<1/N+1e-10
    meta=dict(comparator=comparator,event=kind)
    for i,p in enumerate(price):
        prices.append(dict(**meta,arm=ARMS[i//N],assignment=1+i%N,price=p))
    for t,w in zip(sub,weights):
        if w>0:packing.append(dict(**meta,**dict(zip(ARMS,1+t%N)),mass=w))
    print(comparator,kind,step,n,mass,bound,flush=True)
    return min(1.,bound)

def audit(events,out):
    tuples=np.indices((N,)*5,dtype=np.int16).reshape(5,-1).T
    limits=[];prices=[];packing=[]
    for c,win in events.items():
        upper=pack(tuples,win,c,'win',prices,packing)
        lower=1-pack(tuples,~win,c,'nonwin',prices,packing)
        assert lower-1e-9<=win.mean()<=upper+1e-9
        limits.append(dict(endpoint='QL',comparator=c,frac_both=win.mean(),lower=lower,upper=upper))
    emit(out,'coupling',limits)
    emit(out,'cover',prices)
    emit(out,'packing',packing)

def verify(root,out):
    """Check exported certificates without using the LP solver or its event mask."""
    from decimal import Decimal as D
    import csv
    def records(f):
        with f.open(encoding='utf8',newline='') as stream:
            yield from csv.DictReader(stream)
    values={}
    ids=['145091','145092','197056','268958','132195']
    for file in ['scores.csv','residual_scores.csv']:
        for row in records(root/file):
            study=row.get('study','132195')
            if study not in ids or row.get('source','local')!='local':continue
            if row['endpoint']!='QL' or row['role']!='full' or int(row['assignment'])>N:continue
            k=ids.index(study),int(row['assignment'])-1,row['model']
            assert k not in values
            values[k]=[D(row['brier']),D(row['mae'])]
    checked=0
    # Use exact decimal differences before vectorised evaluation. Bound
    # rounding errors by checking that there are no near-threshold tuples.
    events={}
    for c in C:
        wins=np.ones((N,)*5,dtype=bool)
        for h in range(2):
            terms=[]
            for i in range(5):
                w=D('0.125') if i<2 else D('0.25')
                vals=[float(w*(values[i,j,c][h]-values[i,j,'VoomPlus'][h])) for j in range(N)]
                terms.append(np.array(vals).reshape((1,)*i+(N,)+(1,)*(4-i)))
            gain=sum(terms[::-1])
            assert np.min(abs(gain-EPS))>1e-14
            wins &= gain>EPS
        events[c]=wins
    events['All']=events['Main']&events['MainCal']&events['QLPlus']
    costs=list(records(out/'cover.csv'));weights=list(records(out/'packing.csv'))
    computed={r['comparator']:r for r in records(out/'coupling.csv')}
    for c,event in events.items():
        summary=computed[c]
        assert abs(event.mean()-float(summary['frac_both']))<1e-12
        for event_type,mask in [('win',event),('nonwin',~event)]:
            def subset(table):
                return [z for z in table if z['comparator']==c and z['event']==event_type]
            capacity=np.zeros((5,N))
            total=0.
            for z in subset(weights):
                ix=tuple(int(z[s])-1 for s in ARMS)
                assert all(0<=a<N for a in ix) and mask[ix]
                m=float(z['mass']);assert m>=0
                capacity[np.arange(5),ix]+=m
                total+=m
            assert capacity.max()<=1/N+1e-10
            y=np.full((5,N),np.nan)
            for z in subset(costs):
                y[ARMS.index(z['arm']),int(z['assignment'])-1]=float(z['price'])
            assert np.isfinite(y).all() and y.min()>=0
            lhs=sum(y[i].reshape((1,)*i+(N,)+(1,)*(4-i)) for i in range(5))
            assert lhs[mask].min()>=1-1e-10
            target=float(summary['upper']) if event_type=='win' else 1-float(summary['lower'])
            assert abs(total-target)<1e-9 and abs(y.sum()/N-target)<1e-9
            checked+=1
    print('Verified',checked,'exported primal and dual certificates across',N**5,'tuples.')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Python assertions required.')
    root=Path(sys.argv[1]);out=Path(sys.argv[2])
    if sys.argv[3:]!=['--verify']:
        out.mkdir(exist_ok=True,parents=True)
        audit(tables(read(root),out),out)
    verify(root,out)

