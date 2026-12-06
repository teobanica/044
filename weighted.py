# the weighted problem G_3(n) on V_3(R^4), for real weights n: tests of Schur-concavity, and values on the compositions of N
# G(n) = max_D sum_{ik} n_k log D_ik^2 - 3 sum_k n_k log n_k ; tests of Schur-concavity
import numpy as np
from scipy.optimize import minimize
def D_of(z):
    Q,_=np.linalg.qr(z.reshape(3,4).T); return Q.T
def G(n,tries=40,seed=0):
    rng=np.random.default_rng(seed); n=np.asarray(n,float)
    f=lambda z: -np.sum(n*np.log(D_of(z)**2).sum(0))
    b=min((minimize(f,rng.normal(size=12),method='BFGS',options={'gtol':1e-12}) for _ in range(tries)),key=lambda r:r.fun)
    D=D_of(b.x); return -b.fun-3*np.sum(n*np.log(n)), D
def schur_test(n):
    # sign of (n_i-n_j)(dG/dn_i-dG/dn_j) for all pairs, via the envelope theorem
    g,D=G(n); L=np.log(D**2).sum(0); d=L-3*np.log(n)-3
    return [ (n[i]-n[j])*(d[i]-d[j]) for i in range(4) for j in range(i+1,4)]
if __name__=="__main__":
    rng=np.random.default_rng(1); worst=-1e9
    for t in range(300):
        n=rng.uniform(0.2,3,size=4)
        worst=max(worst,max(schur_test(n)))
    print("max over random weights of (n_i-n_j)(dG_i-dG_j):",worst)
    # integer compositions vs the three-row maxima
    from itertools import combinations_with_replacement
    for N in (5,6,7,9,10):
        res=[]
        for c in combinations_with_replacement(range(1,N),4):
            if sum(c)==N: res.append((G(c,tries=20)[0],c))
        res.sort(reverse=True)
        print(N,"best compositions:",[(round(np.exp(g+3*N*np.log(N)),6),c) for g,c in res[:3]])
