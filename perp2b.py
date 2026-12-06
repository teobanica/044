# problem (B): maximizers of prod x_j^2 y_j^2 over orthonormal x,y orthogonal to (1,...,1);
# Lagrange multipliers lambda_1, lambda_2 of the constraints sum x = sum y = 0, and the defect max|x_j^2-y_j^2|
import numpy as np
from scipy.optimize import minimize
def f(z,N):
    A=np.vstack([np.ones(N),z.reshape(2,N)]); Q,_=np.linalg.qr(A.T); U=Q[:,1:].T
    return -np.sum(np.log(U**2))
def solve(N,tries=120):
    rng=np.random.default_rng(7)
    b=min((minimize(f,rng.normal(size=2*N),args=(N,),method='BFGS',options={'gtol':1e-12}) for _ in range(tries)),key=lambda r:r.fun)
    A=np.vstack([np.ones(N),b.x.reshape(2,N)]); Q,_=np.linalg.qr(A.T); x,y=Q[:,1],Q[:,2]
    # 2/x_j = l1 + 2N x_j + g y_j : least squares for (l1,g)
    l1,g=np.linalg.lstsq(np.stack([np.ones(N),y],1),2/x-2*N*x,rcond=None)[0]
    l2,g2=np.linalg.lstsq(np.stack([np.ones(N),x],1),2/y-2*N*y,rcond=None)[0]
    return np.exp(-b.fun+2*N*np.log(N)),l1,l2,np.max(np.abs(x**2-y**2))
for N in (5,6,7,9,10):
    v,l1,l2,d=solve(N); print(N,"value",round(v,6),"lambda",round(l1,6),round(l2,6),"max|x^2-y^2|",round(d,6))
