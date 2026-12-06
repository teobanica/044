# Hessian of sum log u_ij^2 on the Stiefel manifold, at partial Hadamard points (Lemma 5.1) and at the two-row maxima for N odd (Lemma 5.2)
import numpy as np, sys
def retract(U):
    Q,R=np.linalg.qr(U.T); return (Q*np.sign(np.diag(R))).T
def basis(U):
    p,N=U.shape; rows=[]
    for i in range(p):
        r=np.zeros((p,N)); r[i]=U[i]; rows.append(r.ravel())
        for j in range(i+1,p):
            r=np.zeros((p,N)); r[i]=U[j]; r[j]=U[i]; rows.append(r.ravel())
    _,_,Vt=np.linalg.svd(np.array(rows)); return Vt[len(rows):]
def hess(U,h=1e-4):
    p,N=U.shape; B=basis(U); d=len(B); H=np.zeros((d,d))
    f=lambda v: np.sum(np.log(retract(U+v.reshape(p,N))**2))
    for i in range(d):
        for j in range(i,d):
            e,g=B[i]*h,B[j]*h
            H[i,j]=H[j,i]=(f(e+g)-f(e-g)-f(-e+g)+f(-e-g))/(4*h*h)
    return np.linalg.eigvalsh(H)
if __name__=="__main__":
    H4=np.array([[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]])/2.
    print(np.round(hess(H4[:3]),4)); print(np.round(hess(H4),4))
    H8=np.kron(H4,np.array([[1,1],[1,-1]])/np.sqrt(2)); print(np.unique(np.round(hess(H8[:3]),3)))
    # two rows, N odd: maximum points, eigenvalues -4N, -4(N+1), -4(N-1)
    for N in (3,5,7):
        p=(N-1)//2; b=np.array([-1/(N-1)]*p+[1/(N+1)]*(N-p))
        U=np.stack([np.sqrt(np.abs(b)),np.sign(b)*np.sqrt(np.abs(b))])
        print(N, np.unique(np.round(hess(U),3)))
