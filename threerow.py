# p-row formula, numerical check at p=3: integrate over the 3 Lagrange multipliers s12,s13,s23
import numpy as np
from wg import I_wg, pairings
from fractions import Fraction as F

def chi_mom(j,m):
    r=1
    for t in range(j): r*=m+2*t
    return r

def col_moment(c,Sig):
    idx=[k for k,e in enumerate(c) for _ in range(e)]
    if len(idx)%2: return 0
    tot=0
    for p in pairings(list(range(len(idx)))):
        t=1
        for x,y in p: t=t*Sig[idx[x]][idx[y]]
        tot=tot+t
    return tot

def I_three(a,n,N=70):
    x,w=np.polynomial.legendre.leggauss(N)
    th=x*np.pi/2; wt=w*np.pi/2
    s=np.tan(th); js=wt/np.cos(th)**2
    s12,s13,s23=np.meshgrid(s,s,s,indexing='ij'); J=np.einsum('i,j,k->ijk',js,js,js)
    M=np.zeros(s12.shape+(3,3),complex)
    M[...,0,0]=M[...,1,1]=M[...,2,2]=1
    M[...,0,1]=M[...,1,0]=-1j*s12; M[...,0,2]=M[...,2,0]=-1j*s13; M[...,1,2]=M[...,2,1]=-1j*s23
    det=np.linalg.det(M); Sig=np.linalg.inv(M)
    base=det**(-n/2)*J
    SigL=[[Sig[...,i,j] for j in range(3)] for i in range(3)]
    f=np.ones_like(base)
    for j in range(len(a[0])):
        f=f*col_moment([a[i][j] for i in range(3)],SigL)
    val=(base*f).sum()/base.sum()
    norm=1
    for row in a: norm*=chi_mom(sum(row)//2,n-2)
    return val/norm

tests=[[[2,0,0],[0,2,0],[0,0,2]],[[4,0,0],[0,2,0],[0,0,2]],[[1,1,0],[1,0,1],[0,1,1]],
       [[2,1,1],[1,1,0],[1,0,1]],[[1,1,0],[1,1,0],[0,0,2]],[[2,0,0],[0,1,1],[0,1,1]]]
for n in (10,12):
    for a in tests:
        ex=I_wg(a,n); nu=I_three(a,n)
        print(n,a,float(ex),nu.real,abs(nu.imag))
