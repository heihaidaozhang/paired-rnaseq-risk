"""Sharp Brier and absolute-rate contrasts under nested validation summaries.

Input q,p are matched J-by-n arrays of fixed scores (candidate, reference).
x1, x2 are binary calls on each half and y is the full-panel call vector.
These functions condition on summaries of realized calls, not prospective
estimates of those summaries. They do not assume monotone calls.
"""
import numpy as np

EPS = 1e-10

def _binary(a, n):
    a = np.asarray(a)
    if a.shape != (n,) or not np.all((a == 0) | (a == 1)):
        raise ValueError("Expected one binary label per gene")
    return a.astype(np.int64)

def _score(q, p):
    q, p = (np.atleast_2d(np.asarray(v, float)) for v in (q, p))
    if q.shape != p.shape or q.ndim != 2 or not q.size:
        raise ValueError("Expected matching nonempty pilots-by-genes matrices")
    if not all(np.all((v >= 0) & (v <= 1)) for v in (q,p)):
        raise ValueError("Invalid probabilities")
    return q, p, (q-p).mean(0), float((q*q-p*p).mean())

def _counts(c, d, groups, k, r1, r2):
    n = d.size
    z = [np.sort(d[groups==g]) for g in range(4)]   # 00, 10, 01, 11
    a,b,e,h = map(len,z)
    left = max(0,r1-b,r2-e,r1+r2-k)
    right = min(h,r1,r2,a+r1+r2-k)
    if left > right: raise ValueError("Incompatible margins")
    t = np.arange(left, right+1, dtype=np.int64)
    m = [k-r1-r2+t,r1-t,r2-t,t]
    low = sum(np.r_[0.,np.cumsum(v)][j] for v,j in zip(z,m))
    high = sum(np.r_[0.,np.cumsum(v[::-1])][j] for v,j in zip(z,m))
    v = np.sort(d)
    return dict(b_count_min=float(c-2*v[n-k:].sum()/n), b_count_max=float(c-2*v[:k].sum()/n),
                b_overlap_min=float(c-2*high.max()/n), b_overlap_max=float(c-2*low.min()/n),
                t_min=int(left), t_max=int(right))

def _swap_distance(d, groups, y, diff, eps):
    # Keep all three-way cell totals. A swap changes two labels within a
    # half-membership group. -1 means no such exchange can end strict Brier gain.
    if diff >= -eps: return 0
    increments=[]
    for g in range(4):
        yes = np.sort(d[(groups==g)&(y==1)])[::-1]
        no = np.sort(d[(groups==g)&(y==0)])
        m = min(len(yes), len(no))
        increments.extend(yes[:m]-no[:m])
    gain = np.cumsum(np.sort(increments)[::-1])
    hits = np.flatnonzero(diff+2*gain/len(y) >= -eps)
    return int(hits[0]+1) if len(hits) else -1

def bounds(q,p,x1,x2,k,r1,r2):
    """Compute full-panel sharp contrasts with no individual full-panel labels."""
    q,p,d,c = _score(q,p)
    n = len(d)
    x1,x2 = _binary(x1,n),_binary(x2,n)
    if not all(int(v)==v and 0<=v<=n for v in (k,r1,r2)):
        raise ValueError("Counts must be integers from zero to n")
    k,r1,r2 = map(int,(k,r1,r2))
    a = lambda t: float((abs(q.mean(1)-t)-abs(p.mean(1)-t)).mean())
    out = _counts(c,d,x1+2*x2,k,r1,r2)
    out.update(n_genes=n,k=k,r1=r1,r2=r2,b_half=float(c-d@(x1+x2)/n),
               a_half=(a(x1.mean())+a(x2.mean()))/2, a_full=a(k/n))
    return out

def summarize(q,p,x1,x2,y,eps=EPS):
    """Full retrospective audit. All differences are candidate minus reference."""
    q,p,d,c = _score(q,p)
    n=len(d)
    x1,x2,y=(_binary(v,n) for v in (x1,x2,y))
    out = bounds(q,p,x1,x2,y.sum(),x1@y,x2@y)
    b = float(c-2*d@y/n)
    out['b_full'] = b
    out['swaps_fixed_cells'] = _swap_distance(d,x1+2*x2,y,b,eps)
    out['swaps_count_only'] = _swap_distance(d,np.zeros(n),y,b,eps)
    if not (out['b_count_min']-1e-11<=out['b_overlap_min']<=b+1e-11 and
            b-1e-11<=out['b_overlap_max']<=out['b_count_max']+1e-11):
        raise AssertionError("Endpoint ordering failed")
    qualify = min(out['a_half'],out['b_half'])>eps and out['a_full'] < -eps
    for scope in ('count','overlap'):
        out[scope+'_possible']=int(qualify and out['b_'+scope+'_min'] < -eps)
        out[scope+'_forced']=int(qualify and out['b_'+scope+'_max'] < -eps)
    out['reversed']=int(qualify and b < -eps)
    out['b_count_width']=out['b_count_max']-out['b_count_min']
    out['b_overlap_width']=out['b_overlap_max']-out['b_overlap_min']
    return out
