# three rows: numerical maximization of sum_ij log u_ij^2 on the Stiefel manifold V_3(R^N),
# normalized maxima N^{3N} max, column structure of the maximizers, Hessian spectra there,
# multiplicities of the columns up to sign, and the diagonal of the Lagrange matrix
import numpy as np, sys
from scipy.optimize import minimize
from hessp import hess
def f(z,N):
    Q,_=np.linalg.qr(z.reshape(3,N).T); return -np.sum(np.log(Q**2))
def best(N,tries=150,seed=3):
    rng=np.random.default_rng(seed); b=None
    for t in range(tries):
        r=minimize(f,rng.normal(size=3*N),args=(N,),method='BFGS',options={'gtol':1e-12})
        if b is None or r.fun<b.fun: b=r
    Q,_=np.linalg.qr(b.x.reshape(3,N).T); return -b.fun,Q.T
def doubling(N):
    M=N//2; return (M**(2*M)/((M-1)**(M-1)*(M+1)**(M+1)))**2
if __name__=="__main__":
    for N in [int(a) for a in sys.argv[1:]]:
        F,U=best(N); v=np.exp(F+3*N*np.log(N))
        print("N",N,"N^3N max",v,"doubling" if N%4==2 else "",doubling(N) if N%4==2 else "")
        cols=sorted(tuple(np.round(N*U[:,j]**2,6)) for j in range(N))
        print("  columns N*u^2:",[tuple(float(x) for x in c) for c in cols])
        ev=hess(U); print("  Hessian eigenvalues in",round(float(ev.min()),4),round(float(ev.max()),4))
        cols=[]
        for j in range(N):
            c=U[:,j]*np.sign(U[0,j])
            for k,(d,m) in enumerate(cols):
                if np.allclose(d,c,atol=1e-5): cols[k]=(d,m+1); break
            else: cols.append((c,1))
        L=np.linalg.lstsq(U.T,(2/U).T,rcond=None)[0].T
        print("  column multiplicities up to sign",sorted(m for _,m in cols),"Lagrange diagonal",np.round(np.diag(L),6))
