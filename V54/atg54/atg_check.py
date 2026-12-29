"""Arithmetic tensor geometry counterexample. Python 3.9+, standard library.
Run python atg_check.py [path/to/V53/expected] from any working directory.
The default uses the two project aggregate CSV files alongside this script.
The rows below describe synthetic information channels, not predictions on new patients.
"""
from pathlib import Path
from fractions import Fraction as F
import hashlib, math, csv, sys
root=Path(__file__).resolve().parent
data=Path(sys.argv[1]) if len(sys.argv)>1 else root

def load(name,h):
    b=(data/name).read_bytes()
    assert hashlib.sha256(b).hexdigest()==h
    return list(csv.DictReader(b.decode('utf-8-sig').splitlines()))

def entropy(p):
    return sum(-q*math.log2(q) for q in (p,1-p) if q>0)

def inverse(h):
    lo,hi=0.,.5
    for _ in range(60):
        m=(lo+hi)/2
        if entropy(m)<h:lo=m
        else:hi=m
    return (lo+hi)/2

def matrix(n):
    a=((2,1,1,n-4),(1,1,1,n-3))
    b=((2,1,n-4,1),(1,1,1,n-3))
    def shear(t,k):
        return tuple((x,y,z+k*(x-y),w-k*(x-y)) for x,y,z,w in t)
    assert shear(a,n-5)==b and shear(b,5-n)==a
    assert sum(x*x for row in a for x in row)==sum(x*x for row in b for x in row)
    for t in (a,b):
        assert all(min(r)>0 and sum(r)==n for r in t)
        assert t[0][0]*t[1][1]-t[0][1]*t[1][0]==1
    return a,b

def conditional(p):
    # Frequencies within group have equal mass across the 24 assignments.
    # Each endpoint is repeated exactly as often as sampled.
    v=sorted((r,mass/len(group)) for group,mass in [(P,p),(A,1-p)] for r in group)
    def risk(t):return sum(abs(r-t)*w for r,w in v)
    total=F(0)
    for r,w in v:
        total+=w
        if total>=F(1,2):break
    med=risk(r)
    assert med==min(risk(t) for t,_ in v)
    return med,risk(sum(t*w for t,w in v))

def evaluate(n,label,T):
    col=[(F(x+y,2*n),F(x,x+y)) for x,y in zip(*T)]
    assert sum(w for w,q in col)==1 and sum(w*q for w,q in col)==F(1,2)
    err=sum(w*min(q,1-q) for w,q in col)
    var=sum(w*q*(1-q) for w,q in col)
    # Independently verify through the prediction loss on group indicators.
    assert var==sum((F(x,2*n)*(1-q)**2+F(y,2*n)*q**2) for (x,y),(_,q) in zip(zip(*T),col))
    h=sum(float(w)*entropy(float(q)) for w,q in col)
    b=F(0);c=F(0)
    for w,q in col:
        r,s=conditional(q)
        b+=w*r;c+=w*s
    e=inverse(h)
    assert b>=oracle+gap*err and c>=b
    assert float(err)+1e-13>=e and float(var)+1e-13>=e*(1-e)
    return dict(n=n,channel=label,two_site_bits=1,three_site_bits=1.5,mutual_information_bits=1-h,
                decision_error=err,brier_excess=d2*float(var),brier_information_floor=d2*e*(1-e),
                mean_rate_optimal_mae=err*delta,panel_mae_optimal=b,panel_mae_excess=b-oracle,
                panel_mae_information_floor=float(oracle)+float(gap)*e,panel_mae_brier_rule=c)

if __name__=='__main__':
    X=load('path_geometry.csv','20149940f52fc44bd997b62d8c18a2ac4fadbaF01d83e9d6f53ed9d304113e54'.lower())
    R=load('reversal.csv','71b49994c9923d8f993d39438ebee89f38a6e80c4e89a851ef8ceb7a0fd574a5')
    def groups(field):
        return [F(round(float(r[field])*4504),4504) for r in X]
    P,A=groups('rateP'),groups('rateA')
    assert len(P)==len(A)==24
    for g,f in [(P,'rateP'),(A,'rateA')]:
        assert all(abs(float(v)-float(x[f]))<1e-12 for x,v in zip(X,g))
    delta=sum(P)/len(P)-sum(A)/len(A);gap=min(P)-max(A)
    assert gap>0
    r=[r for r in R if r['view']=='matched']
    assert len(r)==3 and len({k['regret'] for k in r})==1
    d2=4*float(r[0]['regret'])
    assert abs(float(delta)**2/4-float(r[0]['level']))<1e-12
    # Realize the third leg using panel event counts. The proof also
    # holds when this leg records the full binary event vector.
    support=sorted(set(P+A))
    assert any(P.count(t)>0 and not A.count(t) for t in support)
    assert any(A.count(t)>0 and not P.count(t) for t in support)
    oracle=(conditional(F(0))[0]+conditional(F(1))[0])/2
    print('D2, rate gap, support gap, panel oracle MAE, blind panel MAE')
    print(d2,float(delta),float(gap),float(oracle),float(conditional(F(1,2))[0]))
    rows=[]
    for n in [6,12,32,128,1024,65536]:
        a,b=matrix(n)
        tensors=[]
        for t in (a,b):
            tensors.append([[[x*group.count(y) for x in r] for r,group in zip(t,[P,A])] for y in support])
        for aa,bb in zip(*tensors):
            for r,s in zip(aa,bb):
                delta3=(n-5)*(r[0]-r[1])
                assert s==[r[0],r[1],r[2]+delta3,r[3]-delta3]
                assert sorted(s)==sorted(r)
        for tag,t in zip(['A','B'],matrix(n)):
            rows.append(evaluate(n,tag,t))
    out=root/'atg_results.csv'
    with out.open('w',encoding='utf8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        for r in rows:
            writer.writerow({k:format(float(v),'.14g') if isinstance(v,(F,float)) else v for k,v in r.items()})
    print('PASS',len(rows),'synthetic channels')
