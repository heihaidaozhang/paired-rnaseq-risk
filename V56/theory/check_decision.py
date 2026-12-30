"""Compare implementation with exact rational projections and full outcome scans."""
import json
import sys
from pathlib import Path
from itertools import product
import hashlib
import numpy as np
from exact_checks import projection, F

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import decision as dec


def run():
    rng = np.random.RandomState(887013)
    trials = vectors = checked = accepted = 0
    err_projection = err_curve = 0.0
    for n in range(1,9):
        y = np.asarray(list(product((0,1),repeat=n)),float)
        groups = [y.sum(1)==i for i in range(n+1)]
        for j in (1,2,14):
            for z in range(12):
                refs = [rng.randint(0,17,size=(j,n))/16 for _ in range(3)]
                if z==0:
                    refs = [np.zeros((j,n)), np.zeros((j,n)), np.ones((j,n))]
                if z==1:
                    refs = [np.ones((j,n)), np.ones((j,n)), np.zeros((j,n))]
                if z==2:
                    refs = [np.full((j,n),.5)]*3
                a,b = sorted(rng.randint(0,n+1,size=2))
                if z==0: a,b=n,n
                if z==1: a,b=0,0
                a,b = int(a),int(b)
                q = dec.slab(refs[0],a,b)
                exact = np.array([projection(row,a,b) for row in refs[0]],float)
                err_projection = max(err_projection,float(np.max(abs(exact-q))))
                vectors += j
                def losses(p):
                    err = p[:,None,:]-y[None,:,:]
                    return np.array([(err**2).mean((0,2)),abs(err.mean(2)).mean(0)])
                subsets = [refs[:1],refs]
                for rs in subsets:
                    values = np.max([losses(exact)-losses(r) for r in rs],axis=0)
                    truth = np.array([values[:,mask].max(1) for mask in groups]).T
                    cert,safe,db,da = dec.gate(q,rs,a,b)
                    err_curve = max(err_curve,float(np.max(abs(truth-np.stack([db,da])))))
                    expected = np.all(truth<-1e-10,axis=0)
                    assert np.array_equal(safe,expected)
                    assert cert == bool(np.all(expected[a:b+1]))
                    trials += 1
                    checked += len(y)*len(rs)
                    accepted += int(cert)
    assert err_projection<1e-12 and err_curve<1e-12 and accepted>0
    for p,a,b in [([.2],1,0),([.1],0,2),([.1],-1,0),([.4],.5,1),
                  ([float('nan')],0,1),([1.1],0,1),([],0,0)]:
        try:
            dec.slab(p,a,b)
        except ValueError:
            continue
        raise AssertionError('invalid input accepted')
    return dict(decision_sha256=hashlib.sha256(Path(dec.__file__).read_bytes()).hexdigest(),
                numpy_version=np.__version__,gate_checks=trials,accepted=accepted,
                projected_rows=vectors,outcome_comparator_pairs=checked,
                max_projection_error=err_projection,max_loss_curve_error=err_curve)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    print(json.dumps(run(),indent=2))
