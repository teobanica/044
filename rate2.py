# two rows over O_N, all exponents 2k: exact I(2kJ) via Proposition 4.1, and its growth rate in k
from fractions import Fraction as F
from math import comb, factorial
import sys
def poch(x,k):
    r=F(1)
    for t in range(k): r*=x+t
    return r
def Q(k):   # Q_{kk}(x) as coefficient list in x
    c=[F(0)]*(2*k+1)
    for r in range(k+1):
        K=poch(F(-k),r)**2/(poch(F(1,2),r)*factorial(r))*(-1)**r
        # x^r (1-x)^{2k-r}
        for s in range(2*k-r+1):
            c[r+s]+=K*comb(2*k-r,s)*(-1)**s
    return c
def mul(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): c[i+j]+=x*y
    return c
def Phi(k,N):   # E_x[Q^N], x~Beta(1/2,(N-1)/2);  = Phi(2kJ) in the normalization of int
    q=Q(k); p=[F(1)]
    for _ in range(N): p=mul(p,q)
    return sum(c*poch(F(1,2),j)/poch(F(N,2),j) for j,c in enumerate(p))
def I(k,N):
    df=1
    for t in range(2*k-1,0,-2): df*=t
    m=poch(F(N-1),0); m=F(1)
    for j in range(k*N): m*=N-1+2*j
    return Phi(k,N)*F(df**(2*N))/m**2
if __name__=='__main__':
    N=int(sys.argv[1]); K=int(sys.argv[2])
    prev=None
    for k in range(1,K+1):
        v=I(k,N)
        if prev: print(k, float(v/prev)*N**(2*N))
        prev=v
