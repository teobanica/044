# the 2x2 integrals over O_N as balanced 4F3 and very-well-poised 7F6 series, checked in exact arithmetic
# against the two-row formula (tworow.py); exponents 2a+e,2c+e (row 1) and 2b+e,2d+e (row 2), e=0 even, e=1 odd
from fractions import Fraction as Fr
from tworow import I_two
def poch(x,n):
    r=Fr(1)
    for t in range(n): r*=x+t
    return r
def F43(n1,n2,n3,n4,d1,d2,d3,K):
    return sum(poch(n1,k)*poch(n2,k)*poch(n3,k)*poch(n4,k)/(poch(d1,k)*poch(d2,k)*poch(d3,k)*poch(1,k)) for k in range(K+1))
def W76(al,p,a,b,c,d,K):  # very-well-poised 7F6(al; p,-a,-b,-c,-d)
    tot=Fr(0)
    for k in range(K+1):
        # at al=0, (N,e)=(3,0), the series is a limit: (al)_k (al+2k)/al -> 2 k! for k>=1, and 1 for k=0
        lead=(poch(al,k)*(al+2*k)/al) if al!=0 else (Fr(1) if k==0 else 2*poch(1,k))
        t=lead*poch(p,k)/(poch(1+al-p,k)*poch(1,k))
        for x in (a,b,c,d): t*=poch(-x,k)/poch(1+al+x,k)
        tot+=t
    return tot
h=Fr(1,2)
def F21(n,b,c,x):  # terminating 2F1(-n,b;c;x), as a list of coefficients of x^m
    return [poch(-n,m)*poch(b,m)/(poch(c,m)*poch(1,m)) for m in range(n+1)]
def beta_E(coeffs,h,B):  # E[poly(x)] for x ~ Beta(h,B)
    return sum(cm*poch(h,m)/poch(h+B,m) for m,cm in enumerate(coeffs))
def mul(p,q):
    r=[Fr(0)]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q): r[i+j]+=x*y
    return r
def connection_check(a,b,c,d,N,e):
    # proof of Theorem 3.2: J_ab = 2F1(-a,b+h;h;x), R_j = 2F1(-j,j+K;h;x), orthogonal for Beta(h,B),
    # A_j = E[J_ab R_j] and E[R_j^2] in closed form, and E[J_ab J_cd] = sum_j A_j A'_j / E[R_j^2]
    hh=h+e; M=Fr(N-1,2)+e; B=M+b+d; K=hh+B-1
    Jab=F21(a,b+hh,hh,0); Jcd=F21(c,d+hh,hh,0); ok=True
    def A(a,b,j):
        A0=poch(B-b,a)/poch(hh+B,a)
        return A0*(-1)**j*poch(-a,j)*poch(b+hh,j)*poch(B,j)/(poch(hh,j)*poch(B-b,j)*poch(hh+B+a,j))
    norm=lambda j: poch(1,j)*poch(B,j)/(poch(hh,j)*poch(K,j))*K/(K+2*j)
    for j in range(max(a,c)+1):
        R=F21(j,j+K,hh,0)
        if j<=a: ok&= beta_E(mul(Jab,R),hh,B)==A(a,b,j)
        if j<=c: ok&= beta_E(mul(Jcd,R),hh,B)==A(c,d,j)
        ok&= beta_E(mul(R,R),hh,B)==norm(j)
    ok&= beta_E(mul(Jab,Jcd),hh,B)==sum(A(a,b,j)*A(c,d,j)/norm(j) for j in range(min(a,c)+1))
    return ok
def I_4F3(a,b,c,d,N,e):
    M=Fr(N-1,2)+e; S=a+b+c+d
    if e==0:
        P=poch(h,b)*poch(h,d)*poch(h,a+c)*poch(M+b,c)*poch(M+d,a)/(poch(M,a+c)*poch(Fr(N,2),S))
        return P*F43(-a,-c,M+b+d,Fr(N-2,2),M+b,M+d,h-a-c,min(a,c))
    P=-h*poch(h,b+1)*poch(h,d+1)*poch(Fr(3,2),a+c)*poch(M+b,c)*poch(M+d,a)/(poch(M-1,a+c+1)*poch(Fr(N,2),S+2))
    return P*F43(-a,-c,M+b+d,Fr(N-2,2),M+b,M+d,-h-a-c,min(a,c))
def I_7F6(a,b,c,d,N,e):
    M=Fr(N-1,2)+e; S=a+b+c+d; P=Fr(1)
    for x in (a,b,c,d): P*=poch(h+e,x)/poch(M,x)
    P*=poch(M,a+d)*poch(M,b+c)/poch(Fr(N,2)+2*e,S)
    if e==1: P*=-Fr(1,8)/(Fr(N-1,2)*Fr(N,2)*Fr(N+2,2))
    return P*W76(Fr(N-3,2)+e,Fr(N-2,2),a,b,c,d,min(a,b,c,d))
if __name__=="__main__":
    cnt=0; bad=0; cbad=0
    for N in (3,4,5,6,7,8,11,14):
        for a in range(4):
            for b in range(4):
                for c in range(4):
                    for d in range(4):
                        for e in (0,1):
                            x=I_two((2*a+e,2*c+e),(2*b+e,2*d+e),N); cnt+=1
                            if x!=I_4F3(a,b,c,d,N,e) or x!=I_7F6(a,b,c,d,N,e): bad+=1; print("fail",a,b,c,d,N,e,x,I_4F3(a,b,c,d,N,e),I_7F6(a,b,c,d,N,e)) if bad<6 else None
                            if not connection_check(a,b,c,d,N,e): cbad+=1
    print(cnt,"cases, 4F3 and 7F6 (with the limit at (N,e)=(3,0)):",bad,"failures; connection coefficients:",cbad,"failures")
