"""Independent finite-law check. Only integer and rational arithmetic."""
from fractions import Fraction as F
from itertools import combinations,product
from functools import lru_cache
from pathlib import Path
from math import comb
def avg(x):
    v=list(x);return sum(v,F(0))/len(v)
def clip(x):return max(F(0),min(x,F(1)))
def run(P,Y,w):
    # Two-state exchangeable law. Enumerate counts with binomial mass.
    def mass(n,i):return comb(n,i)*w**i*(1-w)**(n-i)
    theta=Y[0]*(1-w)+Y[1]*w
    R=sum(mass(1,i)*(P[i]-theta)**2 for i in range(2))
    @lru_cache(None)
    def bd(n,s):
        z=[0]*(n-s)+[1]*s
        B=avg((P[z[i]]-Y[z[j]])**2 for i in range(n) for j in range(n) if i!=j)
        D=avg((Y[z[i]]-Y[z[j]])**2/2 for i,j in combinations(range(n),2))
        return B,D
    def expected(n,f):return sum(mass(n,i)*f(*bd(n,i)) for i in range(n+1))
    def params(n):
        h=expected(n,lambda b,d:d*d)
        m=expected(n,lambda b,d:(b-R)*d)
        l=clip(m/h) if h else F(0)
        return h,m,l
    def L(n,l):return expected(n,lambda b,d:(b-R-l*d)**2)
    for n in [6,8,10]:
        best=params(n)[2]
        for t in range(4,n-1,2):
            k=n-t
            h,m,l=params(k)
            # Deliberately simple independent learner. Identity holds for any bounded learner.
            rule=[F(i,t) for i in range(t+1)]
            regret=L(k,l)-L(n,best)
            sq=h*sum(mass(t,i)*(a-l)**2 for i,a in enumerate(rule))
            boundary=2*(h*l-m)*sum(mass(t,i)*(a-l) for i,a in enumerate(rule))
            assert min(regret,sq,boundary)>=0
            split=full=saving=F(0)
            for s in range(n+1):
                z=[0]*(n-s)+[1]*s
                vals=[]
                for tr in combinations(range(n),t):
                    r=sum(z[i] for i in tr)
                    b,d=bd(k,s-r)
                    vals.append(b-rule[r]*d)
                a=avg(vals)
                split+=mass(n,s)*avg((v-R)**2 for v in vals)
                full+=mass(n,s)*(a-R)**2
                saving+=mass(n,s)*avg((v-a)**2 for v in vals)
            assert saving>=0 and split-full==saving
            assert split-L(n,best)==regret+sq+boundary
            yield [n,t,k,str(regret),str(sq),str(boundary),str(saving),str(full-L(n,best))]
if __name__=='__main__':
    laws=[(1,9,0,5,2),(4,4,2,9,1),(8,3,0,4,3),(1,7,4,4,2),(6,8,0,2,1)]
    out=['law,b,t,k,budgetCost,weightVarianceAndBias,boundary,assignmentSaving,averagedExcess']
    for j,(a,b,c,d,w) in enumerate(laws):
        for row in run([F(a,10),F(b,10)],[F(c,10),F(d,10)],F(w,4)):
            out.append(','.join(map(str,[j]+row)))
    Path('results/allocation_exact.csv').write_text('\n'.join(out)+'\n')
    print('PASS',len(out)-1,'exact checks')

