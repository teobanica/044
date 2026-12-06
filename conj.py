# test Conjectures 7.4 / 7.5 of int (2x2 case) using the exact two-row formula
from fractions import Fraction as F
from math import factorial, comb
from tworow import I_two
def pdf(x):  # paper convention x!! = (x-1)(x-3)... stopping at 1 or 2
    r=1; t=x-1
    while t>=1: r*=t; t-=2
    return r
def gcomb(x,k):  # binomial with integer x possibly small
    r=F(1)
    for t in range(k): r*=F(x-t,t+1)
    return r
def f(a,b,c,d,n):
    return I_two((a,c),(b,d),n)/(pdf(a+d+n-2)*pdf(b+c+n-2))
def rhs_even(a,b,c,d,n):
    S=lambda k: (a+k)*(b+k)*(c+k)*(d+k)
    Fk=lambda k: pdf(a+k)*pdf(b+k)*pdf(c+k)*pdf(d+k)
    P=pdf(a+b+c+d+n-1)
    pre=F(factorial(n-2)*pdf(n-2),P)*F(Fk(0),Fk(n-2))
    tot=F(0)
    for r in range(min(a,b,c,d)//2+1):
        num=1; den=1
        for t in range(r): num*=S(-2*t); den*=S(n-1+2*t)
        tot+=F(n+4*r-3,n-3)*gcomb(n+2*r-4,2*r)*F(num,den)
    return pre*tot
def rhs_odd(a,b,c,d,n):
    S=lambda k: (a+k)*(b+k)*(c+k)*(d+k)
    Fk=lambda k: pdf(a+k)*pdf(b+k)*pdf(c+k)*pdf(d+k)
    P=pdf(a+b+c+d+n-1)
    pre=-F(factorial(n-2)*pdf(n),P)*F(Fk(1),Fk(n-1))
    tot=F(0)
    for r in range((min(a,b,c,d)-1)//2+1):
        num=1; den=1
        for t in range(r): num*=S(-1-2*t); den*=S(n+2*t)
        tot+=F(n+4*r-1,(n-1)*(n-3))*gcomb(n+2*r-3,2*r+1)*F(num,den)
    return pre*tot
bad=0;cnt=0
for n in (6,7,9,12):
  for a in range(0,9,2):
    for b in range(0,9,2):
      for c in range(0,9,2):
        for d in range(0,9,2):
          cnt+=1
          if f(a,b,c,d,n)!=rhs_even(a,b,c,d,n): bad+=1; print("even fail",a,b,c,d,n,f(a,b,c,d,n)/rhs_even(a,b,c,d,n))
  for a in range(1,9,2):
    for b in range(1,9,2):
      for c in range(1,9,2):
        for d in range(1,9,2):
          cnt+=1
          if f(a,b,c,d,n)!=rhs_odd(a,b,c,d,n): bad+=1; print("odd fail",a,b,c,d,n,f(a,b,c,d,n)/rhs_odd(a,b,c,d,n)) if bad<5 else None
print(cnt,"tests,",bad,"failures")
