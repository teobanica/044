# three rows, any N>=3: the Laplace constant C_N in I(2k I_3) ~ C_N Pi_N^k k^{-d/2}, d = 3N-6, at the points T_N.
# The Hessian of F = sum log u_ij^2 on V_3(R^N) at a critical point T, in the embedded metric, is
#   Hess(xi,xi) = -2 sum xi_ij^2/T_ij^2 - tr(xi^t Lambda xi),  xi tangent (T xi^t + xi T^t = 0),
# with Lambda the Lagrange multiplier matrix, 2/T_ij = (Lambda T)_ij. Also counts the maximum points (the orbit of T_N)
# and, for 4|N, compares with the partial Hadamard case of Theorem 5.5 (brute force count of 3xN partial Hadamard matrices).
import itertools, math
import numpy as np
from explicit3 import config
def lagrange(T):
    # Lambda = (2/T) T^t (T T^t)^{-1} = (2/T) T^t, symmetric at a critical point
    L=(2/T)@T.T
    return (L+L.T)/2, np.abs(L-L.T).max()
def hess_det(T):
    p,N=T.shape; L,asym=lagrange(T)
    n=p*N; M=np.zeros((n,n))
    for a in range(n):
        xi=np.zeros(n); xi[a]=1; X=xi.reshape(p,N)
        M[:,a]=(2*X/T**2+L@X).reshape(n)
    # tangent space: kernel of xi -> sym(T xi^t)
    cons=[]
    for i in range(p):
        for j in range(i,p):
            C=np.zeros((p,N)); C[i]+=T[j]; C[j]+=T[i]; cons.append(C.reshape(n))
    Q,_=np.linalg.qr(np.array(cons).T,mode='complete'); B=Q[:,len(cons):]
    A=B.T@M@B; A=(A+A.T)/2; ev=np.linalg.eigvalsh(A)
    return ev, asym
def orbit_size(T):
    p,N=T.shape
    cols={}
    for c in T.T:
        key=tuple(np.round(np.abs(c),10)*np.sign(c[0]) if False else np.round(c*np.sign(c[0]),10))
        cols[key]=cols.get(key,0)+1
    mult=list(cols.values()); stab=0
    for P in itertools.permutations(range(p)):
        for sg in itertools.product((1,-1),repeat=p):
            R=np.zeros((p,p))
            for i in range(p): R[i,P[i]]=sg[i]
            new={}
            for key,m in cols.items():
                c=R@np.array(key); k2=tuple(np.round(c*np.sign(c[0]),10)); new[k2]=new.get(k2,0)+m
            if new==cols: stab+=1
    return (2**p*math.factorial(p)//stab)*math.factorial(N)*2**N//math.prod(math.factorial(m) for m in mult)
def sphere(m): return 2*math.pi**((m+1)/2)/math.gamma((m+1)/2)
def constant(N):
    T,_,_=config(N); T=np.array(T,float); p=3; d=p*N-p*(p+1)//2
    ev,asym=hess_det(T); assert ev.min()>0 and len(ev)==d
    logdet=np.sum(np.log(ev)); M=orbit_size(T)
    vol=2**(p*(p-1)/4)*sphere(N-1)*sphere(N-2)*sphere(N-3)
    logC=math.log(M)+d/2*math.log(2*math.pi)-math.log(vol)-logdet/2
    Pi=float(np.prod(T**2))
    return Pi,M,ev.min(),ev.max(),logC,asym
def K_formula(N):  # orbit size from Proposition 8.1
    k,e=divmod(N,4)
    return math.comb(4,e)*2**N*math.factorial(N)//(math.factorial(k+1)**e*math.factorial(k)**(4-e))
def h3(N):  # brute force number of 3xN partial Hadamard matrices
    vs=[np.array(v) for v in itertools.product((1,-1),repeat=N)]; c=0
    for a in vs:
        for b in vs:
            if a@b: continue
            for x in vs:
                if a@x==0 and b@x==0: c+=1
    return c
if __name__=="__main__":
    for N in (4,8):
        Pi,M,lo,hi,logC,_=constant(N); d=3*N-6
        vol=2**1.5*sphere(N-1)*sphere(N-2)*sphere(N-3)
        th=math.log(h3(N))+d/2*math.log(2*math.pi)-math.log(vol)-d/2*math.log(4*N)
        print("N=%d check against Theorem 5.5: orbit %d, eigenvalues in [%.6f,%.6f], log C %.10f vs %.10f"%(N,M,lo,hi,logC,th))
    T,_,_=config(3); ev,_=hess_det(np.array(T,float))
    print("N=3 Hessian eigenvalues",np.round(ev,10),"(expected 27/2, 18, 18)")
    print("N=3 C_3 = %.12f vs 2 sqrt6/(27 sqrt pi) = %.12f"%(math.exp(constant(3)[4]),2*math.sqrt(6)/(27*math.sqrt(math.pi))))
    for N in [3,5,6,7,9,10,11,13,14,15]:
        Pi,M,lo,hi,logC,asym=constant(N)
        print("N=%2d Pi_N=%.6e orbit %d (formula %d) Hessian eigenvalues in [%.4f,%.4f] C_N=%.6e (Lambda asym %.1e)"%(N,Pi,M,K_formula(N),lo,hi,math.exp(logC),asym))
    bad=[N for N in range(3,60) if orbit_size(np.array(config(N)[0],float))!=K_formula(N)]
    print("orbit size = K_N formula for 3<=N<60:", "yes" if not bad else bad)
