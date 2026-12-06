# three rows: the explicit conjectured maximum points, built from the 4 column types and their multiplicities;
# checks that they are critical points of F = sum log u_ij^2 on V_3(R^N), with negative definite Hessian,
# and that F matches the closed-form value
import numpy as np, sys
from hessp import hess
def config(N):
    k=N//4; r4=N%4
    if r4==0:
        D=np.array([[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1]])/2.; n=[k]*4
    elif r4==2:
        a,b=k,k+1; u=np.sqrt(a/(2*(a+b))); v=np.sqrt(b/(2*(a+b)))
        D=np.array([[-u,u,-v,v],[.5,.5,.5,.5],[-.5,-.5,.5,.5]]); n=[a,a,b,b]
    else:
        b,a=(k+1,k) if r4==1 else (k,k+1)
        r=np.sqrt(b/N); x=(2-r)/3; y=(1+r)/3; w=np.sqrt(r*(2-r)/3)
        D=np.array([[-x,-y,-x,-w],[x,-x,-y,w],[-y,-x,x,w]]); n=[a,a,a,b]
    cols=[D[:,m]/np.sqrt(n[m]) for m in range(4) for _ in range(n[m])]
    return np.array(cols).T, D, n
def closed_form(N):
    k=N//4; r4=N%4
    if r4==0: return 1.0
    if r4==2:
        M=N//2; return (M**(2*M)/((M-1)**(M-1)*(M+1)**(M+1)))**2
    b,a=(k+1,k) if r4==1 else (k,k+1)
    r=np.sqrt(b/N); x=(2-r)/3; y=(1+r)/3; w2=r*(2-r)/3
    v=((w2/b)**(3*b) if b>0 else 1.0)*(x**4*y**2/a**3)**(3*a)
    return v*N**(3*N)
if __name__=="__main__":
    for N in range(3,16):
        U,D,n=config(N)
        orth=np.abs(U@U.T-np.eye(3)).max()
        L=np.linalg.lstsq(U.T,(2/U).T,rcond=None)[0].T
        crit=np.abs(L@U-2/U).max()
        ev=hess(U)
        print(N,"weights",n,"|UU^t-1|",f"{orth:.1e}","Lagrange residual",f"{crit:.1e}",
              "Hessian max",round(float(ev.max()),3),"N^3N prod",round(float(np.exp(np.sum(np.log(U**2))+3*N*np.log(N))),10),
              "closed form",round(float(closed_form(N)),10))
