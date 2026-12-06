# N=3: independent check of the three-row Laplace constant C_3 = 2 sqrt6/(27 sqrt pi), with Pi_3 = (16/729)^3,
# by computing I(2k 1_3) = int_{O_3} prod u_ij^{2k} du with a tensor Gauss-Legendre rule in Euler angles,
# and comparing with C_3 Pi_3^k k^{-3/2} (1+O(1/k)), the O(1/k) being removed by Richardson extrapolation
import numpy as np, math
def euler_integral(k,n=600):
    x,w=np.polynomial.legendre.leggauss(n)
    al=np.pi*(x+1); wa=np.pi*w            # alpha, gamma in [0,2pi]
    cb=x; wb=w                             # cos beta in [-1,1]
    sb=np.sqrt(1-cb**2); tot=0.0
    ca,sa=np.cos(al),np.sin(al)
    for i in range(n):                     # loop over beta, vectorize alpha x gamma
        A=ca[:,None]; B=sa[:,None]; C=ca[None,:]; D=sa[None,:]
        c,s=cb[i],sb[i]
        # R = Rz(alpha) Ry(beta) Rz(gamma)
        u=[[A*c*C-B*D, -A*c*D-B*C, A*s+0*C],
           [B*c*C+A*D, -B*c*D+A*C, B*s+0*C],
           [-s*C+0*A, s*D+0*A, c+0*A*C]]
        lp=sum(np.log(u[a][b]**2) for a in range(3) for b in range(3))
        f=np.exp(k*(lp-3*math.log(16/729)))  # normalized by Pi_3^k
        tot+=wb[i]*(wa[:,None]*wa[None,:]*f).sum()
    return tot/(8*np.pi**2)                 # Haar on SO(3); the O_3 integral is the same, the integrand being even
C3=2*math.sqrt(6)/(27*math.sqrt(math.pi))
ks=[20,40,80,160]; r=[]
for k in ks:
    v=euler_integral(k,n=200+6*k)*k**1.5
    r.append(v); print("k=%3d  I(2k 1_3) Pi_3^-k k^(3/2) = %.10f"%(k,v))
for i in range(len(ks)-1):
    print("Richardson %3d,%3d: %.10f"%(ks[i],ks[i+1],2*r[i+1]-r[i]))
print("C_3 = 2 sqrt6/(27 sqrt pi) = %.10f"%C3)
