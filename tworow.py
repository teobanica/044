# two-row formula: I(a;b) = [row normalizations] * E_x[ prod_j G_{a_j b_j} ],  x ~ Beta(1/2,(n-1)/2)
from fractions import Fraction as F
from math import comb, factorial
from wg import I_wg

def dfo(m):  # standard double factorial (m-1)!!-style for pair counts: number of pairings of m points
    if m%2: return 0
    r=1
    for t in range(m-1,0,-2): r*=t
    return r

def gauss_poly(a,b):
    # coefficients c_m of rho^m in E[X^a Y^b], unit variances, covariance rho
    return {m: comb(a,m)*comb(b,m)*factorial(m)*dfo(a-m)*dfo(b-m)
            for m in range(min(a,b)+1) if (a-m)%2==0 and (b-m)%2==0}

def poch(x,k):
    r=F(1)
    for t in range(k): r*=x+t
    return r

def beta_mom(k,l,n):  # E[x^k (1-x)^l], x~Beta(1/2,(n-1)/2)
    return poch(F(1,2),k)*poch(F(n-1,2),l)/poch(F(n,2),k+l)

def I_two(a,b,n):
    A,B=sum(a),sum(b)
    if A%2 or B%2: return F(0)
    S2=(A+B)//2
    # product of column polynomials in rho; rho=i s, so rho^m -> i^m s^m
    poly={0:F(1)}
    for x,y in zip(a,b):
        g=gauss_poly(x,y); new={}
        for m1,c1 in poly.items():
            for m2,c2 in g.items(): new[m1+m2]=new.get(m1+m2,0)+c1*c2
        poly=new
    tot=F(0)
    for m,c in poly.items():
        assert m%2==0
        k=m//2  # i^m s^m = (-1)^k s^{2k};  s^{2k}(1+s^2)^{-S2} = x^k (1-x)^{S2-k}
        tot+=c*(-1)**k*beta_mom(k,S2-k,n)
    chi=lambda j,m: poch(F(m,2),j)*2**j   # E[chi2_m^j]
    return tot/(chi(A//2,n-1)*chi(B//2,n-1))

if __name__=="__main__":
    tests=[((2,0),(0,2)),((2,2),(0,0)),((4,),(0,)),((1,1),(1,1)),((2,1,1),(0,1,1)),
           ((3,1),(1,3)),((2,2),(2,2)),((4,2),(0,2)),((1,1,0),(1,1,2)),((3,1),(3,1)),((1,1,1,1),(1,1,1,1))]
    for n in (5,7,10):
        for a,b in tests:
            if sum(a)+sum(b)>8: continue
            x=I_wg([list(a),list(b)],n); y=I_two(a,b,n)
            print(n,a,b,x,y,"OK" if x==y else "FAIL")
