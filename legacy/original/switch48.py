"""Second check: exact Bernoulli-law binomial sum in raw units, no U kernels or derived moment inputs."""
from fractions import Fraction as F
from math import factorial
import csv
def risk(k,p,low,high):
 a,x=low;b,y=high;theta=x*(1-p)+y*p
 r=(a-theta)**2*(1-p)+(b-theta)**2*p
 err0=err1=s=0
 for i in range(k+1):
  j=k-i
  w=F(factorial(k),factorial(i)*factorial(j))*p**i*(1-p)**j
  raw=(j*(j-1)*(a-x)**2+i*(i-1)*(b-y)**2+i*j*((a-y)**2+(b-x)**2))/(k*(k-1))
  u=raw-i*j*(y-x)**2/(k*(k-1))
  s+=w*u;err0+=w*(raw-r)**2;err1+=w*(u-r)**2
 assert s==r
 return err0,err1
def run():
 with open('switch48.csv','w',newline='') as f:
  w=csv.writer(f);w.writerow(['law','k','raw','signed','gain','fraction'])
  for k in range(2,51):
   u,v=risk(k,F(1,4),(F(51,80),F(0)),(F(63,80),F(1,5)))
   assert (u-v)==F(3,400)**2*(1-F(11,2*k)+F(4,k*(k-1)))
   assert (u>v)==(k==2 or k>=5)
   w.writerow(['double',k,float(u),float(v),float(u-v),str(u-v)])
   u,v=risk(k,F(1,5),(F(1),F(0)),(F(1),F(1)))
   assert (u>v)==(k>=10)
   w.writerow(['single',k,float(u),float(v),float(u-v),str(u-v)])
 print('PASS exact 98 comparisons')
if __name__=='__main__':run()
