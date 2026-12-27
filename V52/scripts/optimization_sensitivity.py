"""Post hoc consequences of the fixed historical objective bound. No training.
First establish the historical bound before reading any target label. The target
observations enter only the calculation of the original margins on fixed support.
"""
from pathlib import Path
import argparse,csv,gzip
from fractions import Fraction as Q
import numpy as np
from development_certificate import S,A0,B0,D,around,sigmoid_bounds,certify
TOL=Q(1,10**14)
def readcsv(f):
    with f.open(encoding='utf8',newline='') as t:return list(csv.DictReader(t))
def rounding(z,p):
    # Maximum absolute distance between each stored binary64 forecast and
    # the enclosure of the logistic function evaluated at the exact input.
    maximum=Q(0)
    for x,v in zip(z.ravel().tolist(),p.ravel().tolist()):
        n,d=x.as_integer_ratio()
        lo,hi=sigmoid_bounds(A0*d+B0*n,D*d)
        q=Q.from_float(v)
        maximum=max(maximum,abs(Q(lo,S)-q),abs(Q(hi,S)-q))
    return maximum
def exact_margins(q,source,y):
    # Store the exact probability dyadics with a common integer denominator.
    n,g=q.shape
    assert n==len(source)==14 and source.shape==q.shape and y.shape[1]==g
    assert np.isin(source,[0,1]).all() and np.isin(y,[0,1]).all()
    full=int(source.sum())
    bias=gain=hist=Q(0)
    for u,lab in zip(q.tolist(),source):
        pairs=[x.as_integer_ratio() for x in u]
        den=max(t[1] for t in pairs)
        v=[t*(den//d) for t,d in pairs]
        mean=Q(sum(v),g*den)
        hmean=Q(full-int(lab.sum()),(n-1)*g)
        v2=Q(sum(t*t for t in v),den*den*g)
        for events in y.tolist():
            observed=Q(sum(events),g)
            pp=Q(sum(t for t,k in zip(v,events) if k),g*den)
            bias+=mean-observed
            gain+=mean**2-2*mean*observed-v2+2*pp
            hist+=hmean**2-2*hmean*observed-v2+2*pp
    return tuple(t/(n*len(y)) for t in [bias,gain,hist])

def report(folder,replay,trained,cert,source):
    rec=certify(trained)
    if cert is not None:
        [p]=readcsv(cert)
        assert p=={k:str(v) for k,v in rec.items()},'Mismatched certificate'
    h=Q(rec['probabilityShiftUpper'])
    with np.load(source,allow_pickle=False) as z:
        probs,original=z['p'],z['y']
    design=np.load(folder/'source_statistics.npy',allow_pickle=False)
    means=np.load(folder/'v51_means.npy',allow_pickle=False)
    assert design.shape==probs.shape==original.shape==(14,5141) and means.shape==(14,)
    assert np.isfinite(probs).all() and (probs>=0).all() and (probs<=1).all()
    assert np.max(abs(design))<=12 and np.max(abs(probs.mean(1)-means))<1e-11
    rd=rounding(design,probs)
    assert rd<Q(1,10**12)
    total=min(Q(1),h+rd)
    rows=[]
    for study,n,g in [('244679',2,4590),('283313',1,4440)]:
        with gzip.open(replay/('target'+study+'.tsv.gz'),'rt',encoding='utf8') as f:
            t=list(csv.DictReader(f,delimiter='\t'))
        ids=[int(r['row'])-1 for r in t]
        assert len(set(ids))==len(t)==g and 0<=min(ids)<=max(ids)<5141
        labels=np.array([[int(r['y1_'+str(j)]) for r in t] for j in range(1,n+1)],int)
        bias,gain,history=exact_margins(probs[:,ids],original[:,ids],labels)
        # For a fixed binary label, squared loss is 2-Lipschitz in probability.
        # The own mean can move by the same amount. The historical rate is fixed.
        d=dict(study=study,mapped=g,panels=n,sourceValues=probs.size,
               calculationErrorUpper=around(rd,'up',24),probabilityLimit=around(total,'up',24),
               signedErrorUpper=around(bias+total,'up'),ownGainLower=around(gain-4*total,'down'),
               historicalGainUpper=around(history+2*total,'up'),
               preservesUnderprediction=(bias+total< -TOL),
               preservesOwnMeanAdvantage=(gain-4*total>TOL),
               preservesHistoricalLoss=(history+2*total< -TOL))
        rows.append(d)
    return rows

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--source-dir',type=Path,default=Path('payload'))
    cli.add_argument('--development',type=Path,default=Path('payload'))
    cli.add_argument('--source',type=Path,default=Path('payload/frozen_source.npz'))
    cli.add_argument('--certificate',type=Path,help='Optionally require the historical certificate CSV to agree.')
    cli.add_argument('--output',type=Path,default=Path('checks/development_transfer.csv'))
    a=cli.parse_args()
    if not __debug__:raise SystemExit('Enable assertions.')
    rows=report(a.source_dir,Path('replay'),a.development,a.certificate,a.source)
    a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    for r in rows:print(r)
