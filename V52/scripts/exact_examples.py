"""Check identities by finite enumeration using rational arithmetic only.

Small illustrations of the endpoints. No human data or library statistics.
"""
from fractions import Fraction as F
from itertools import combinations,product
from collections import defaultdict
from pathlib import Path
import csv
def avg(z):
 q=list(z)
 return sum(q,F(0))/len(q)
def example(npos):
 # A uniformly permuted finite set of eight fixed blocks with P=1/2.
 p=F(1,2)
 y=[int(i<npos) for i in range(8)]
 r=(p-avg(y))**2
 def raw(v):return avg((p-y[i])**2 for i in v)
 def signed(v):return raw(v)-avg(F((y[i]-y[j])**2,2) for i,j in combinations(v,2))
 def rest(a,b):return tuple(i for i in a if i not in b)
 def estimate(tr,te):
    def label(v):
        h=signed(rest(tr,v))
        return (raw(v)-h)**2-(signed(v)-h)**2
    return signed(te) if avg(map(label,combinations(tr,2)))>F(1,10**14) else raw(te)
 all8=tuple(range(8));d=defaultdict(list)
 for six in combinations(all8,6):
    h=signed(rest(all8,six));c=max(0,signed(six))
    roles=[estimate(rest(six,te),te) for te in combinations(six,2)]
    bar=avg(roles)
    fields={'signed':signed(six),'H':h,'C':c,'S':bar,
      'lossC':(c-h)**2,'lossS':avg((s-h)**2 for s in roles),
      'mseC':(c-r)**2,'mseS':avg((s-r)**2 for s in roles),
      'shift':2*(c-bar)*(h-r),'variance':avg((s-bar)**2 for s in roles)}
    assert fields['lossS']==(bar-h)**2+fields['variance']
    for k,v in fields.items():d[k].append(v)
 out={k:avg(v) for k,v in d.items()}
 out['disagreementGap']=out['lossS']-out['lossC']
 out['trueGap']=out['mseS']-out['mseC']
 assert out['disagreementGap']-out['trueGap']==out['shift']
 assert out['signed']==out['H']==r-avg((u-avg(y))**2 for u in y)/7
 return dict(ones=npos,archiveRisk=r,**out)
def check_polynomial():
 # Exact mean over 3 hypothetical source allocations and 2 weight roles.
 cases=[(F(1,10),[F(1,8),F(1,5)],[F(7,10),F(3,5)]),
        (F(1,40),[F(-1,20),F(1,36)],[F(1,8),F(2,5)]),
        (F(0),[F(1,10),F(-1,10)],[F(1,2),F(4,5)])]
 def gap(u,v):
    def one(c,s,p):
        h=avg((q-u)*(q-v) for q in p)
        return avg((r-h)**2 for r in s)-(c-h)**2
    return avg(one(*z) for z in cases)
 a=avg(avg(r*r for r in s)-c*c+2*(c-avg(s))*avg(q*q for q in p) for c,s,p in cases)
 b=-4*avg((c-avg(s))*avg(p) for c,s,p in cases)
 k=2*avg(c-avg(s) for c,s,p in cases)
 assert k!=0
 for x in map(F,('0','1/7','1/3','1/2','3/5','1')):
    exp=sum((x if u else 1-x)*(x if v else 1-x)*gap(u,v) for u,v in product(range(2),repeat=2))
    assert gap(x,x)==a+b*x+k*x*x==exp
 assert gap(F(1,2),F(1,2))!=(gap(0,0)+gap(1,1))/2
 return a,b,k
def main():
 x=[example(k) for k in range(9)]
 assert x[1]['disagreementGap']==-F(1,48) and x[1]['trueGap']>0
 assert x[1]['trueGap']==F(5,768) and x[2]['disagreementGap']==F(5,192)
 assert x[4]['disagreementGap']==-F(3,560) and x[4]['trueGap']==F(1,16)
 for i,row in enumerate(x):
    assert list(row.values())[1:]==list(x[8-i].values())[1:]
 out=Path('checks');out.mkdir(exist_ok=True)
 with (out/'rational.csv').open('w',newline='',encoding='utf8') as f:
    w=csv.DictWriter(f,fieldnames=x[0],lineterminator='\n');w.writeheader();w.writerows(x)
 print('ones,disagreement gap,conditional gap,shift')
 for r in x[:5]:print(r['ones'],r['disagreementGap'],r['trueGap'],r['shift'])
 print('Exact risk polynomial verified',*[str(v) for v in check_polynomial()])
if __name__=='__main__':main()
