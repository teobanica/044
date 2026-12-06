# finiteness in Lemma 6.2: the solutions c of c_i (Lambda c)_i = 2 are finitely many (at most 8) unless the homogeneous
# quadratic map c -> c o Lambda c has a nonzero complex zero, i.e. unless det(Lambda) = 0 or |Lambda_ij| = 2N for some i != j.
# This checks that Lambda is positive definite at the points T_N, and at the local maxima found from random starts.
import numpy as np
from scipy.optimize import minimize
from explicit3 import config
def F(U): return np.sum(np.log(U**2))
def lam(U):
    L=(2/U)@U.T; return (L+L.T)/2
def polar(X):
    w,V=np.linalg.eigh(X@X.T); return V@np.diag(w**-0.5)@V.T@X
def local_max(N,rng):
    X=rng.normal(size=(3,N))
    f=lambda x: -F(polar(x.reshape(3,N)))
    r=minimize(f,X.ravel(),method='BFGS',options={'gtol':1e-10,'maxiter':5000})
    return polar(r.x.reshape(3,N))
if __name__=="__main__":
    rng=np.random.default_rng(1)
    for N in range(5,40):
        if N%4==0: continue
        U=np.array(config(N)[0],float); ev=np.linalg.eigvalsh(lam(U))
        worst=1e9
        if N<=15:
            for _ in range(60):
                V=local_max(N,rng); worst=min(worst,np.linalg.eigvalsh(lam(V)).min()/N)
        print("N=%2d  eigenvalues of Lambda at T_N / N: %s   random local maxima, min eigenvalue / N: %s"%(N,np.round(ev/N,4),"%.4f"%worst if worst<1e9 else "-"))

def solutions(L,starts=4000,rng=None):
    # real solutions of c_i (Lambda c)_i = 2, by Newton from random starts, deduplicated
    rng=rng or np.random.default_rng(0); sols=[]
    for _ in range(starts):
        c=rng.normal(size=3)*rng.uniform(0.1,2)/np.sqrt(L[0,0])
        for it in range(100):
            Fv=c*(L@c)-2; J=np.diag(L@c)+np.diag(c)@L
            try: d=np.linalg.solve(J,Fv)
            except np.linalg.LinAlgError: break
            c=c-d
            if np.abs(d).max()<1e-14: break
        if np.abs(c*(L@c)-2).max()<1e-10 and not any(np.abs(c-s).max()<1e-7 for s in sols): sols.append(c)
    return sols
def conic_check():
    # at most 8 real solutions, also on the special families |Lambda_ij| equal, det(Lambda)=0, |Lambda_ij|=m
    rng=np.random.default_rng(2); m=10.0; worst=0
    fams=[lambda: rng.uniform(-2*m,2*m,3), lambda: np.array([1,1,1])*rng.uniform(-2*m,2*m)*np.array([1,1,rng.choice([-1,1])]),
          lambda: np.array([m,rng.uniform(-2*m,2*m),rng.uniform(-2*m,2*m)])]
    for f in fams:
        for _ in range(40):
            l=f(); L=np.array([[m,l[0],l[1]],[l[0],m,l[2]],[l[1],l[2],m]])
            worst=max(worst,len(solutions(L,600,rng)))
    return worst
