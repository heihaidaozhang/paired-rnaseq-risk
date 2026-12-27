"""Direct high-precision evaluation of the frozen objective and one feasible dual.

Optional check of a small difference lost to cancellation in binary64. This program
uses the decimal elementary functions, no higher-level numerical package and no
model fitting. It is a numerical comparison, not an interval proof. Numpy is used
only to import the historical arrays. See DEVELOPMENT.md.
"""
from argparse import ArgumentParser
from collections import Counter
from decimal import Decimal as D, localcontext
from pathlib import Path
import csv
import numpy as np


def run(source, cert_path, places):
    rows=list(csv.DictReader((source/'development_index.csv').open(encoding='utf8')))
    counts=Counter(r['study'] for r in rows)
    assert len(counts)==15 and len(rows)==348
    with np.load(source/'development_scores.npz',allow_pickle=False) as f:
        x,y=f['z'],f['y']
    assert len(x)==len(y)==550561
    assert all(yi in (0,1) for yi in y.tolist())
    assert all(-12<=zi<=12 for zi in x.tolist())
    a=D.from_float(-2.9197880475487454)
    b=D.from_float(0.7340060990725358)
    lam=D(1)/2000
    def passes():
        k=0
        for r in rows:
            m=int(r['sampled'])
            assert m==min(1600,int(r['genes'])) and int(r['first'])==k
            unit=D(1)/(len(counts)*counts[r['study']]*m)
            for z, label in zip(x[k:k+m].tolist(),y[k:k+m].tolist()):
                z=D.from_float(z)
                u=a+z*b
                p=D(1)/(1+(-u).exp())
                yield unit,z,label,p
            k+=m
        assert k==len(y)

    # Pass 1. Evaluate the Bernoulli log score directly rather than from softplus.
    f=lam*b*b
    ga=D(0)
    gb=2*lam*b
    for w,z,label,p in passes():
        r=w*(p-label)
        ga+=r
        gb+=z*r
        f-=w*(p if label else 1-p).ln()
    # Pass 2. Evaluate the dual objective without using the gradient-based gap bound.
    ent=mean=moment=D(0)
    for w,z,label,p in passes():
        q=p-ga
        assert 0<q<1
        ent-=w*(q*q.ln()+(1-q)*(1-q).ln())
        mean+=w*(q-label)
        moment+=w*z*(q-label)
    dual=ent-moment**2/(4*lam)
    gap=f-dual
    [cert]=csv.DictReader(cert_path.open(encoding='utf8'))
    assert abs(mean)<D(10)**(10-places)
    assert D(cert['gradInterceptLower']) <= ga <= D(cert['gradInterceptUpper'])
    assert D(cert['gradSlopeLower']) <= gb <= D(cert['gradSlopeUpper'])
    assert 0<=gap<=D(cert['objectiveGapUpper'])
    data={'decimalPrecision':places,'observations':len(x),'gradIntercept':ga,'gradSlope':gb,
          'objective':f,'dual':dual,'gap':gap,'absoluteFeasibilityResidual':abs(mean)}
    return data


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions for this check.')
    p=ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,default=Path('payload'))
    p.add_argument('--certificate',type=Path,default=Path('checks/development_certificate.csv'))
    p.add_argument('--output',type=Path,default=Path('checks/development_decimal.csv'))
    p.add_argument('--precision',type=int,choices=range(40,81),default=50)
    opt=p.parse_args()
    with localcontext() as ctx:
        ctx.prec=opt.precision
        values=run(opt.input,opt.certificate,ctx.prec)
        print('Precision',ctx.prec,'paired historical objective and dual difference',values['gap'])
    with opt.output.open('w',encoding='utf8',newline='') as f:
        writer=csv.DictWriter(f,list(values),lineterminator='\n')
        writer.writeheader()
        writer.writerow(values)
