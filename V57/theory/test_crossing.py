"""Independent direct oracle for the paired-count bounds. Synthetic tests only."""
from itertools import product, combinations_with_replacement
from pathlib import Path
import hashlib, json
from collections import Counter
import numpy as np
from crossing import summarize

def case(p, q, den, X, a, b, totals, worst, report):
    # All entries scaled by den. Use direct integer sums of residuals,
    # not the signed-score reduction or an LP characterization.
    n = len(a)
    block = X[:, :, None] * den
    bdiff = (((block-q.T)**2 - (block-p.T)**2)).sum(axis=(1,2))
    adiff = (abs(block.sum(1)-q.sum(1)) - abs(block.sum(1)-p.sum(1))).sum(1)
    db = n*len(p)*den**2
    da = n*len(p)*den
    ai,bi = [np.where(np.all(X==t,axis=1))[0][0] for t in [a,b]]
    halfb = int(bdiff[ai]+bdiff[bi])
    halfa = int(adiff[ai]+adiff[bi])
    k = X.sum(1)
    # Cells for fully-fixed membership. Kept separate from the three margins.
    V = np.stack([X@(a*b),X@((1-a)*b),X@(a*(1-b)),X@((1-a)*(1-b))],axis=1)
    for i,y in enumerate(X):
        ro = summarize(q/den,p/den,a,b,y)
        eligible = (k==k[i])
        overlap = eligible & (X@a==a@y) & (X@b==b@y)
        cells = np.all(V==V[i],axis=1)
        qualifying = (halfb>0 and halfa>0 and adiff[i]<0)
        chk = {'a_half':halfa/(2*da), 'b_half':halfb/(2*db),
               'a_full':adiff[i]/da,'b_full':bdiff[i]/db}
        for name,mask in [('count',eligible), ('overlap',overlap)]:
            chk['b_'+name+'_min']=bdiff[mask].min()/db
            chk['b_'+name+'_max']=bdiff[mask].max()/db
            assert ro[name+'_possible']==int(qualifying and np.any(bdiff[mask]<0))
            assert ro[name+'_forced']==int(qualifying and np.all(bdiff[mask]<0))
        for name,mask in [('swaps_count_only',eligible),('swaps_fixed_cells',cells)]:
            options=X[mask & (bdiff>=0)]
            dist=int(np.min(np.sum(abs(options-y),axis=1))//2) if len(options) else -1
            assert ro[name]==dist
        tvalues=V[overlap,0]
        assert ro['t_min']==tvalues.min() and ro['t_max']==tvalues.max()
        assert ro['reversed']==int(qualifying and bdiff[i]<0)
        for f,val in chk.items():
            worst[f]=max(worst[f],abs(float(ro[f])-val))
        assert max(worst.values()) < 1.e-12
        totals['triples']+=1
        totals['realized_reversals']+=ro['reversed']
        totals['overlap_forced']+=ro['overlap_forced']
        totals['count_forced']+=ro['count_forced']
        totals['strictly_tighter']+=int(ro['b_overlap_width']+1e-10<ro['b_count_width'])
        if ro['overlap_forced'] and not ro['count_forced'] and 'witness' not in report:
            report['witness']=dict(p=p.tolist(),q=q.tolist(),den=den,x1=a.tolist(),x2=b.tolist(),y=y.tolist(),metrics=ro)
def check():
    rng=np.random.default_rng(570037)
    report={};totals=Counter();worst=Counter()
    for n in range(1,8):
        X=np.array(list(product(range(2),repeat=n)),dtype=np.int64)
        for pilots in [1,3,14]:
            den=8
            p=rng.integers(0,den+1,size=(pilots,n))
            q=rng.integers(0,den+1,size=(pilots,n))
            pairs=product(X,repeat=2) if n<=4 else [(X[i],X[j]) for i,j in rng.integers(0,len(X),size=(15,2))]
            for a,b in pairs:case(p,q,den,X,a,b,totals,worst,report)
    assert totals['overlap_forced']>totals['count_forced'] and totals['strictly_tighter']>0
    report.update(totals=totals,max_errors=worst,seed=570037,
                  script_sha256=hashlib.sha256(Path(__file__).with_name('crossing.py').read_bytes()).hexdigest())
    return report
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    print(json.dumps(check(),indent=2))
