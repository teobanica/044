# the multiplier integral of Theorem 1.4, written as a joint integral over x in R^{pN} and S, with exponent
#   E(x,S) = 2k sum_ij log x_ij - sum_j x_j^t (1-iS) x_j / 2,
# has its critical points at x = sqrt(2kN) u, S = i L/(2N), with u a critical point of F on V_p(R^N) and L the off-diagonal
# part of the Lagrange matrix Lambda of u. This checks the critical point equations at T_N (p=3), and prints S*.
import numpy as np
from explicit3 import config
def check(U,k=7):
    p,N=U.shape; Lam=(2/U)@U.T; Lam=(Lam+Lam.T)/2; L=Lam-2*N*np.eye(p); S=1j*L/(2*N)
    X=np.sqrt(2*k*N)*U; A=np.eye(p)-1j*S
    rx=np.abs(2*k/X-A@X).max()                      # d/dx
    G=X@X.T; rs=np.abs(G-np.diag(np.diag(G))).max()  # d/dS_il, i != l: sum_j x_ij x_lj = 0
    return S, rx, rs
if __name__=="__main__":
    for N in (4,5,6,7,8,9,10,11):
        U=np.array(config(N)[0],float); S,rx,rs=check(U)
        s=S.imag
        print("N=%2d  S* = i*(s12,s13,s23) = i*(%.6f, %.6f, %.6f)   residuals %.1e %.1e"%(N,s[0,1],s[0,2],s[1,2],rx,rs))
