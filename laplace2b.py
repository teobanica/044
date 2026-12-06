# exact asymptotics of I(2kJ), two rows: Laplace constant of Theorem 5.3 vs exact values, extrapolated in 1/k
import numpy as np
from math import comb, pi, gamma, log, sqrt, exp
from rate2 import I
area=lambda m: 2*pi**(m/2)/gamma(m/2)
def const(N):
    d=2*N-3
    if N%2==0:
        M=float(N)**(-2*N); cnt=2**N*comb(N,N//2); det=(4*N)**d
    else:
        M=1/((N-1)**(N-1)*(N+1)**(N+1)); cnt=2**(N+1)*comb(N,(N-1)//2)
        det=(4*(N+1))**((N-1)//2)*(4*N)**(N-1)*(4*(N-1))**((N-3)//2)
    return M, cnt*(2*pi)**(d/2)/(sqrt(2)*area(N)*area(N-1)*sqrt(det))
for N in (3,4,5,6):
    M,C=const(N); d=2*N-3; K=36 if N<5 else 24
    ks=list(range(K-8,K+1,2)); v=[float(I(k,N))/(M**k*k**(-d/2)) for k in ks]
    A=np.array([[k**(-j) for j in range(len(ks))] for k in ks])
    print(N, "extrapolated",np.linalg.solve(A,np.array(v))[0], "predicted",C)
