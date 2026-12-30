"""Probability calibration and paired assignment summaries. No project imports."""
from itertools import combinations
from math import log, sqrt
import numpy as np
from scipy.optimize import minimize
from scipy.special import expit, logit

LOSSES = ("brier", "rate")
TOL = 1e-10


def losses(prob, y):
    """One row per gene, one column per candidate."""
    y = np.asarray(y, float)
    return np.column_stack((np.square(prob-y[:, None]).mean(0),
                            np.abs(prob.mean(0)-y.mean())))


def choose(score):
    return int(np.flatnonzero(score <= np.min(score)+TOL)[0])


def train(groups):
    """Equal study weights, equal panel weights within study, equal gene weights within panel."""
    x, y, w = [], [], []
    for panels in groups.values():
        for p, calls in panels:
            x.append(logit(np.clip(p, 1e-6, 1-1e-6)))
            y.append(calls)
            w.append(np.full(len(p), 1/(len(groups)*len(panels)*len(p))))
    x, y, w = np.vstack(x), np.concatenate(y), np.concatenate(w)
    if np.unique(y).size < 2:
        raise ValueError("Both observed classes are required in every calibration training fold.")
    coef = []
    for col in x.T:
        def objective(b):
            t = b[0]+b[1]*col
            r = (expit(t)-y)*w
            return (np.dot(w, np.logaddexp(0,t)-y*t)+.0005*b[1]**2,
                    np.array([r.sum(), np.dot(r,col)+.001*b[1]]))
        fit = minimize(objective,[0.,1.],method="BFGS",jac=True,options={"gtol":1e-9})
        if not np.isfinite(fit.x).all() or np.max(abs(fit.jac))>1e-6:
            raise ValueError("Calibration failed to converge.")
        coef.append(fit.x)
    return np.asarray(coef)


def transform(p, coef):
    return expit(coef[:,0]+coef[:,1]*logit(np.clip(p,1e-6,1-1e-6)))


def calibrate(development, sizes, original, forced):
    """Only the supplied external panels can update coefficients or zero-guide decisions."""
    fitted, fixed, info = {}, {}, []
    for size in sizes:
        if not development:
            if forced is None:
                raise ValueError("Provide --development or a prespecified --default-model.")
            fitted[size] = original
            fixed[size] = [forced,forced]
            continue
        groups = development.get(size, {})
        if len(groups)<2:
            raise ValueError(f"Size {size} requires two or more independent development studies.")
        fold = []
        for hold in groups:
            coef = train({k:v for k,v in groups.items() if k!=hold})
            fold.append(np.mean([losses(transform(p,coef),y) for p,y in groups[hold]],axis=0))
        cv = np.mean(fold,axis=0)
        coef = train(groups)
        fitted[size] = transform(original,coef)
        fixed[size] = [choose(c) if forced is None else forced for c in cv.T]
        for j,(a,b) in enumerate(coef):
            info.append(dict(size=size,index=j,studies=len(groups),intercept=a,slope=b,
                             cv_brier=cv[j,0],cv_rate=cv[j,1]))
    return fitted,fixed,info


def allocations(n,sizes,guides,repeats,seed,influence):
    """Nested target prefixes, disjoint nested guide prefixes, optional one-pair perturbations."""
    total = max(sizes)+max(guides)
    if total+int(influence)>n:
        raise ValueError(f"Need at least {total+int(influence)} paired people.")
    rng = np.random.default_rng(seed)
    jobs, records = {}, []
    def key(a):
        k = tuple(sorted(int(i) for i in a))
        return jobs.setdefault(k,len(jobs))
    def save(a,draw,position):
        evaluation = {s:key(a[:s]) for s in sizes}
        planning = {g:key(a[max(sizes):max(sizes)+g]) for g in guides if g}
        records.append((draw,position,evaluation,planning))
    for j in range(1,repeats+1):
        a = rng.permutation(n)
        save(a,j,0)
        if j==1 and influence:
            for pos in range(total):
                b=a.copy()
                b[pos]=a[total]
                save(b,j,pos+1)
    return jobs,records


def direction(a,b):
    return 1 if a>b+TOL else -1 if b>a+TOL else 0


def support(p,base,metric):
    """Extreme no-guide-minus-selected contrasts over any candidate and any binary vector."""
    delta=p[:,base,None]-p
    if metric=="rate":
        width=np.max(np.abs(delta.mean(0)))
        return -width,width
    offset=(delta*(p[:,base,None]+p)).mean(0)
    return ((offset-2*np.maximum(delta,0).mean(0)).min(),
            (offset-2*np.minimum(delta,0).mean(0)).max())


def evaluate(names,raw,probs,fixed,labels,plans,sizes,guides,penalties,alpha):
    """Aggregate decisions conditional on this observed pool and this set of candidate arrays."""
    scores,choices,sensitivity = [],[],[]
    matrices = {}
    for draw,pos,targets,gset in plans:
        for m in sizes:
            y=labels[targets[m]]
            risk=losses(probs[m],y)
            low=choose(probs[m].mean(0))
            if not pos:
                for stage,p in (("input",raw),("evaluated",probs[m])):
                    q=losses(p,y)
                    matrices[stage,m,draw]=q
                    for j,name in enumerate(names):
                        scores.append(dict(draw=draw,size=m,stage=stage,model=name,calls=int(y.sum()),
                                           genes=len(y),forecast=p[:,j].mean(),brier=q[j,0],rate=q[j,1]))
            for g in guides:
                guide=losses(probs[g],labels[gset[g]]) if g else None
                for k,metric in enumerate(LOSSES):
                    base=fixed[m][k]
                    win=choose(guide[:,k]) if g else base
                    best=choose(risk[:,k])
                    gain=risk[base,k]-risk[win,k]
                    item=dict(draw=draw,size=m,guide=g,loss=metric,default=names[base],choice=names[win],
                              oracle=names[best],selected_loss=risk[win,k],gain=gain,
                              low_rate_choice=names[low],gain_vs_low_rate=risk[low,k]-risk[win,k],
                              regret=risk[win,k]-risk[:,k].min(),net=gain-g*penalties[k],
                              guide_calls=int(labels[gset[g]].sum()) if g else "")
                    if pos:
                        sensitivity.append(dict(replaced_slot=pos,**item))
                    else:
                        choices.append(item)
    repeats=sum(pos==0 for _,pos,_,_ in plans)
    changes=[]
    for a,b in combinations(sizes,2):
        for i,j in combinations(range(len(names)),2):
            for stage in ("input","evaluated"):
                switches=[]
                for draw in range(1,repeats+1):
                    before,after=(matrices[stage,m,draw] for m in (a,b))
                    signs=np.array([[direction(r[i,k],r[j,k]) for k in range(2)] for r in (before,after)])
                    one,two=signs[0]*signs[1]==-1
                    switches.append([one,two,one or two,one and two and signs[0,0]==signs[0,1],
                                     np.any(signs[:,0]!=signs[:,1]) or np.any(signs==0)])
                counts=np.sum(switches,axis=0)
                changes.append(dict(stage=stage,small=a,large=b,first=names[i],second=names[j],draws=repeats,
                                    brier_flips=counts[0],rate_flips=counts[1],either=counts[2],
                                    joint=counts[3],no_common_strict_winner=counts[4]))
    # Paired gains in [-1,1] under independent random permutations of one fixed pool.
    # Union bound over all requested (size, positive guide size, metric) decisions.
    tests=max(1,len(sizes)*(len(guides)-1)*len(LOSSES))
    factor=sqrt(log(2*tests/alpha)/(2*repeats))
    summary=[]
    for m in sizes:
        for g in guides:
            for k,metric in enumerate(LOSSES):
                def relevant(z):
                    return z['size']==m and z['guide']==g and z['loss']==metric
                rows=list(filter(relevant,choices))
                gain=np.array([r['gain'] for r in rows])
                cost=g*penalties[k]
                lo,hi=support(probs[m],fixed[m][k],metric)
                radius=(hi-lo)*factor
                lower,upper=(max(lo,gain.mean()-radius),min(hi,gain.mean()+radius)) if g else (0.,0.)
                vals=[z['gain'] for z in sensitivity if relevant(z)]
                summary.append(dict(size=m,guide=g,loss=metric,draws=repeats,default=rows[0]['default'],
                    calls_zero=sum(r['guide_calls']==0 for r in rows) if g else "",
                    mean_loss=np.mean([r['selected_loss'] for r in rows]),
                    mean_regret=np.mean([r['regret'] for r in rows]),
                    worse_draws=sum(r['regret']>TOL for r in rows),
                    changed=sum(r['choice']!=r['default'] for r in rows),
                    mean_gain=gain.mean(),q05=np.quantile(gain,.05),q95=np.quantile(gain,.95),
                    mean_gain_vs_low_rate=np.mean([r['gain_vs_low_rate'] for r in rows]),
                    cost=cost,net=gain.mean()-cost,mc_net_low=lower-cost,mc_net_high=upper-cost,
                    first_swap_gain_min=min(vals) if vals else "",first_swap_gain_max=max(vals) if vals else "",
                    conditional_decision="baseline" if not g else "guide" if lower>cost else
                    "default" if upper<cost else "unresolved"))
    return dict(scores=scores,choices=choices,stability=changes,summary=summary,influence=sensitivity)

