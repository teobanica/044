# three rows: the defect -log(N^{3N} Pi_N) of the maximum with respect to the Hadamard bound N^{-3N},
# computed from the closed formulae in 60-digit decimal arithmetic; checks the expansions
# 3/N - 3eps/(2N^2) for N odd (eps = 1 for N = 1(4), -1 for N = 3(4)) and 4/N + 8/(3N^3) for N = 2(4),
# also the exact series of log(N^{3N} Pi_N) = N g(r) for N odd, in exact rational arithmetic,
# and prints the values N^{3N} Pi_N for 3 <= N <= 40, used in the picture of Section 8
from decimal import Decimal as D, getcontext
getcontext().prec=60
def defect(N):
    k,e=divmod(N,4); n=D(N)
    if e==0: return D(0)
    if e==2:
        M=n/2; return -2*(2*M*M.ln()-(M-1)*(M-1).ln()-(M+1)*(M+1).ln())
    a,b=(k,k+1) if e==1 else (k+1,k)
    r=(D(b)/n).sqrt()
    t=3*a*((2-r)**4*(1+r)**2/(729*D(a)**3)).ln()
    if b>0: t+=3*b*(r*(2-r)/(3*b)).ln()
    return -(t+3*n*n.ln())
if __name__=="__main__":
    for N in [4*10**k+e for k in (3,4,5,6) for e in (1,2,3)]:
        e=N%4; d=defect(N); n=D(N)
        if e==2: print("N=%8d  N^3 (defect - 4/N) = %.10f  (expected 8/3)"%(N,float(n**3*(d-4/n))))
        else:
            eps=1 if e==1 else -1
            print("N=%8d  N^2 (defect - 3/N) = %.10f  (expected %.1f)"%(N,float(n*n*(d-3/n)),-1.5*eps))
    print(" ".join("(%d,%.4f)"%(N,float((-defect(N)).exp())) for N in range(3,41)))

    # exact series: log(N^{3N} Pi_N) = N g(r), r = 1/2 + d, r^2 = 1/4 + 3eps/(4N)
    from fractions import Fraction as F
    K=6
    def mul(a,b): 
        r=[F(0)]*K
        for i in range(K):
            for j in range(K-i): r[i+j]+=a[i]*b[j]
        return r
    def lin(c0,c1): return [F(c0),F(c1)]+[F(0)]*(K-2)
    def log1p(a):  # log(1+a), a[0]=0
        r=[F(0)]*K; p=[F(1)]+[F(0)]*(K-1)
        for n in range(1,K):
            p=mul(p,a); r=[x+F((-1)**(n+1),n)*y for x,y in zip(r,p)]
        return r
    def logl(c):  # log(1+c*d) as series in d
        return log1p([F(0),F(c)]+[F(0)]*(K-2))
    add=lambda a,b:[x+y for x,y in zip(a,b)]
    sc=lambda s,a:[s*x for x in a]
    # r=1/2+d: (2-r)/(3r) = (1-2d/3)/(1+2d); (2-r)^4/(27(1-r)^3(1+r)) = (1-2d/3)^4/((1-2d)^3 (1+2d/3))
    L1=add(logl(F(-2,3)),sc(-1,logl(2)))
    L2=add(add(sc(4,logl(F(-2,3))),sc(-3,logl(-2))),sc(-1,logl(F(2,3))))
    r2=mul(lin(F(1,2),1),lin(F(1,2),1))
    g=add(mul(sc(3,r2),L1),mul(add([F(1)]+[F(0)]*(K-1),sc(-1,r2)),L2))
    print("g(1/2+d) coefficients:",[str(x) for x in g])
    # d as series in t=1/N: d = sqrt(1/4+3eps t/4)-1/2 = (1/2)(sqrt(1+3eps t)-1)
    for eps in (1,-1):
        # sqrt(1+u) series
        u=[F(0),F(3*eps)]+[F(0)]*(K-2)
        s=[F(0)]*K; p=[F(1)]+[F(0)]*(K-1); c=F(1)
        for n in range(K):
            s=[x+c*y for x,y in zip(s,p)]; p=mul(p,u); c=c*(F(1,2)-n)/(n+1)
        d=sc(F(1,2),add(s,[F(-1)]+[F(0)]*(K-1)))
        G=[F(0)]*K; p=[F(1)]+[F(0)]*(K-1)
        for n in range(K):
            G=add(G,sc(g[n],p)); p=mul(p,d)
        # log(N^{3N}Pi) = N*G(t): coefficients of t^0,t^1,... 
        print("eps",eps,": coefficients of 1/N, 1/N^2, 1/N^3 in log(N^{3N} Pi_N):",[str(x) for x in G[2:5]])
        # compare with log((N-1)/(N+2)) or log((N-2)/(N+1)): log(1-a t)-log(1+b t)
        a,b=(1,2) if eps==1 else (2,1)
        H=add(log1p([F(0),F(-a)]+[F(0)]*(K-2)),sc(-1,log1p([F(0),F(b)]+[F(0)]*(K-2))))
        print("        same for log((N-1)/(N+2)) or log((N-2)/(N+1)):",[str(x) for x in H[1:4]])
