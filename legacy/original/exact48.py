"""Exact finite laws. Does not import the empirical estimator or any fitted table."""
from fractions import Fraction as F
from math import factorial
from itertools import combinations,product
from csv import writer
def allocations(k,d):
 if d==1:yield (k,);return
 for n in range(k+1):
  for u in allocations(k-n,d-1):yield (n,)+u
def check(law,k):
 weights,p,y=map(list,zip(*law))
 q=[F(x,sum(weights)) for x in weights]
 E=lambda f:sum(w*f(x,z) for w,x,z in zip(q,p,y))
 mu=E(lambda x,z:z)
 r=E(lambda x,z:(x-mu)**2)
 d=E(lambda x,z:x-mu)
 b=E(lambda x,z:(z-mu)**2)
 h3=E(lambda x,z:(z-mu)**3)
 h4=E(lambda x,z:(z-mu)**4)
 c=E(lambda x,z:(x-mu)*(z-mu))
 cov=E(lambda x,z:(x-mu)**2*(z-mu)**2)-r*b
 lin=h4-b*b+2*cov-4*d*h3
 quad=2*(4*c*b-b*b)
 pred=b*b+lin/k+quad/(k*(k-1))
 tot=u=m0=m1=proj=0
 for a in allocations(k,len(law)):
  prob=F(factorial(k));P=Y=P2=Y2=PY=0
  for n,w,x,z in zip(a,q,p,y):
   prob*=w**n/factorial(n);P+=x*n;Y+=z*n;P2+=x*x*n;Y2+=z*z*n;PY+=x*z*n
  # compute directly using cross sums
  raw=((k-1)*(P2+Y2)-2*(P*Y-PY))/(k*(k-1))
  signed=raw-(k*Y2-Y*Y)/(k*(k-1))
  u+=signed*prob;tot+=prob
  m0+=prob*(raw-r)**2;m1+=prob*(signed-r)**2;proj+=prob*(max(0,signed)-r)**2
 assert tot==1 and u==r and m0-m1==pred and proj<=m1
 return [float(z) for z in [r,b,lin,quad,m0,m1,proj,pred]]+[str(pred)]
def main():
 laws={'adverse':[(4,10,0),(1,10,10)],'positive':[(4,0,0),(1,10,10)],
 'negative':[(4,10,0),(1,0,10)],'shared':[(2,1,7),(1,8,3),(5,4,1)],
 'degenerate':[(3,8,4),(2,0,4)],'balanced':[(1,1,3),(1,9,3),(1,1,7),(1,9,7)],
 'null':[(1,1,1)],'reverse':[(1,1,0),(3,9,1),(3,3,5),(1,7,9)]}
 rows=[]
 for name,law in laws.items():
  for k in [2,3,4,5,6,8,9,12,18,24,36]:
   rows.append([name,k]+check([(w,F(x,10),F(z,10)) for w,x,z in law],k))
 with open('exact48.csv','w',newline='') as f:
  w=writer(f);w.writerow('law k risk variance linear second MSEraw MSEsigned MSEplus gain exact'.split());w.writerows(rows)
 print('EXACT PASS',len(rows))
if __name__=='__main__':main()
