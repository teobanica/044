# the weighted problem G_3(n) in quaternion coordinates: D = 3 rows of the SO_4 matrix h -> p h q*, (p,q) unit quaternions
import numpy as np
from scipy.optimize import minimize
def Lmat(p):  # left multiplication by p, basis 1,i,j,k
    a,b,c,d=p
    return np.array([[a,-b,-c,-d],[b,a,-d,c],[c,d,a,-b],[d,-c,b,a]])
def Rmat(q):  # right multiplication by q
    a,b,c,d=q
    return np.array([[a,-b,-c,-d],[b,a,d,-c],[c,-d,a,b],[d,c,-b,a]])
def M(p,q):
    p=p/np.linalg.norm(p); q=q/np.linalg.norm(q); qc=q*np.array([1,-1,-1,-1])
    return Lmat(p)@Rmat(qc)
def Gq(n,tries=60,seed=0,rows=(1,2,3)):
    n=np.asarray(n,float); rng=np.random.default_rng(seed)
    f=lambda z: -np.sum(n*np.log(M(z[:4],z[4:])[list(rows)]**2).sum(0))
    b=min((minimize(f,rng.normal(size=8),method='BFGS',options={'gtol':1e-12}) for _ in range(tries)),key=lambda r:r.fun)
    p=b.x[:4]/np.linalg.norm(b.x[:4]); q=b.x[4:]/np.linalg.norm(b.x[4:])
    return -b.fun-3*np.sum(n*np.log(n)),p,q
if __name__=="__main__":
    from weighted import G
    for n in [(1,1,1,2),(1,1,2,2),(1,2,2,2),(2,2,3,3),(0.7,1.3,2.1,0.4)]:
        gq,p,q=Gq(n); g,_=G(n)
        print(n,"quaternion",round(gq,9),"direct",round(g,9))
        print("   p",np.round(p,5),"q",np.round(q,5))
