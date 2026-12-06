# three rows: numerical check of the orthant duality proof of Theorem 7.7.
# Lambda = Lagrange matrix of T_N, psi(c) = sum log c_i^2 - c^t Lambda c/2, concave on each open orthant.
# Checks: Lambda >= 0 with the stated eigenvalues; on each orthant class s used by T_N, max psi = l_s - 3 at the
# column c_s; the identity (1-r)^3(1+r) - r^3(2-r) = 1-2r and the ordering of the values l_s; the S_4 action of
# the signed row permutations on the 4 classes; the linear independence of the matrices c_s c_s^t;
# and F(U) <= F(T_N) on random frames and on random perturbations of T_N.
import itertools, numpy as np
from scipy.optimize import minimize
from explicit3 import config
def cls(c):
    s=np.sign(c); return tuple((s*np.prod(s)).astype(int))
def lagrange(T):
    L=(2/T)@T.T; return (L+L.T)/2
F=lambda U: np.sum(np.log(U**2))
rng=np.random.default_rng(1)
signed=[(P,sg) for P in itertools.permutations(range(3)) for sg in itertools.product((1,-1),repeat=3)]
img=set()
for P,sg in signed:
    R=np.zeros((3,3))
    for i in range(3): R[i,P[i]]=sg[i]
    img.add(tuple(cls(R@np.array(v,float)) for v in [(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]))
print("signed row permutations induce",len(img),"permutations of the 4 classes (S_4 has 24)")
r=lambda x: np.sqrt(x); print("max |(1-r)^3(1+r)-r^3(2-r)-(1-2r)| on [0,1]:",max(abs((1-t)**3*(1+t)-t**3*(2-t)-(1-2*t)) for t in np.linspace(0,1,1001)))
worst=0
for N in list(range(3,42))+[97,98,99,101,250,401]:
    T,D,n=config(N); L=lagrange(T); ev=np.linalg.eigvalsh(L)
    cs={}
    for c in T.T: cs[cls(c)]=c
    err=0
    for s,c in cs.items():
        psi=lambda x: -np.inf if np.any(np.sign(x)!=np.sign(c)) else np.sum(np.log(x**2))-x@L@x/2
        best=-np.inf
        for _ in range(20):
            x0=np.abs(c)*np.exp(rng.normal(size=3))*np.sign(c)
            res=minimize(lambda y:-psi(np.sign(c)*np.exp(y)),np.log(np.abs(x0)),method='BFGS',options={'gtol':1e-12})
            best=max(best,-res.fun)
        err=max(err,abs(best-(np.sum(np.log(c**2))-3)))
    l={s:np.sum(np.log(c**2)) for s,c in cs.items()}
    rank=np.linalg.matrix_rank(np.array([np.outer(c,c).ravel() for c in cs.values()]),tol=1e-10)
    FT=F(T); viol=0
    for _ in range(300):
        A=rng.normal(size=(3,N)); U=np.linalg.qr(A.T)[0].T
        if F(U)>FT+1e-9: viol+=1
        V=T+rng.normal(size=T.shape)*rng.choice([1e-3,1e-2,1e-1]); V=np.linalg.qr(V.T)[0].T
        V=V*np.sign(np.sum(V*T,axis=1))[:,None]
        if F(V)>FT+1e-9: viol+=1
    worst=max(worst,err)
    print("N=%3d Lambda eigenvalues %s classes %d rank(c_s c_s^t) %d  max psi - (l_s-3) %.1e  values l_s %s  violations %d"
          %(N,np.round(ev,4),len(cs),rank,err,sorted(set(np.round(list(l.values()),6))),viol))
print("worst orthant error %.1e"%worst)
