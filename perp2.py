# two orthonormal rows orthogonal to the all-one vector: max of prod x_j^2 y_j^2, normalized by N^{2N}
import numpy as np, sys
from scipy.optimize import minimize
def f(z,N):
    A=np.vstack([np.ones(N),z.reshape(2,N)]); Q,_=np.linalg.qr(A.T); U=Q[:,1:].T
    return -np.sum(np.log(U**2))
rng=np.random.default_rng(5)
for N in (5,6,7,8,9,10,14):
    b=min((minimize(f,rng.normal(size=2*N),args=(N,),method='BFGS') for _ in range(120)),key=lambda r:r.fun)
    M=N//2; pred=(M**(2*M)/((M-1)**(M-1)*(M+1)**(M+1)))**2 if N%4==2 else None
    print(N, np.exp(-b.fun+2*N*np.log(N)), pred)
