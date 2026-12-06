# three rows, weighted problem on V_3(R^4) in quaternion charts: the orbit of the explicit point T_N under the
# symmetries (signed row permutations, column permutations within weight classes, column signs), in the charts used
# by bbcert.c (p: v0=1, Voronoi cell of 1 for the binary octahedral group; q: cube chart w_cw=1), and a certificate,
# in outward-rounded interval arithmetic, that F is strictly concave on a cube of radius rho around each orbit point
# usage: python3 cubes.py N rho  -> writes cubes_N.txt (chart cw, 6 coordinates): the orbit points within 0.05 of the chart
# domain, then checks concavity on the rho-cubes around those meeting the domain, and prints fstar and the Hessian bound (an independent check of the concavity test done in bbcert.c)
import sys, itertools, math
import numpy as np
from explicit3 import config
def Lmat(p):
    a,b,c,d=p; return np.array([[a,-b,-c,-d],[b,a,-d,c],[c,d,a,-b],[d,-c,b,a]])
def Rmat(q):
    a,b,c,d=q; return np.array([[a,-b,-c,-d],[b,a,d,-c],[c,-d,a,b],[d,c,-b,a]])
conj=lambda q: q*np.array([1,-1,-1,-1])
E=np.eye(4)
A=np.zeros((3,4,4,4))
for a in range(4):
    for b in range(4): A[:,:,a,b]=(Lmat(E[a])@Rmat(conj(E[b])))[1:,:]
def quat_of_rot(X):  # unit p with L(p)R(p*) = X (4x4, X[0,0]=1), Shepperd's method
    Q=X[1:,1:]; t=[1+Q[0,0]+Q[1,1]+Q[2,2],1+Q[0,0]-Q[1,1]-Q[2,2],1-Q[0,0]+Q[1,1]-Q[2,2],1-Q[0,0]-Q[1,1]+Q[2,2]]
    m=int(np.argmax(t)); r=np.sqrt(t[m])/2; p=np.zeros(4); p[m]=r
    if m==0: p[1:]=[(Q[2,1]-Q[1,2])/(4*r),(Q[0,2]-Q[2,0])/(4*r),(Q[1,0]-Q[0,1])/(4*r)]
    if m==1: p[[0,2,3]]=[(Q[2,1]-Q[1,2])/(4*r),(Q[0,1]+Q[1,0])/(4*r),(Q[0,2]+Q[2,0])/(4*r)]
    if m==2: p[[0,1,3]]=[(Q[0,2]-Q[2,0])/(4*r),(Q[0,1]+Q[1,0])/(4*r),(Q[1,2]+Q[2,1])/(4*r)]
    if m==3: p[[0,1,2]]=[(Q[1,0]-Q[0,1])/(4*r),(Q[0,2]+Q[2,0])/(4*r),(Q[1,2]+Q[2,1])/(4*r)]
    if np.abs(Lmat(p)@Rmat(conj(p))-X).max()>1e-9: raise RuntimeError("rotation extraction failed")
    return p
def pq_of_D(D):
    r0=np.linalg.svd(D)[2][-1]; M=np.vstack([r0,D])
    if np.linalg.det(M)<0: M[0]=-M[0]
    c=M[:,0]                                  # = p q*
    X=Rmat(conj(c))@M                          # h -> M(h) c* = p h p*
    p=quat_of_rot(X); q=conj(Lmat(conj(p))@c)  # q* = p* c
    assert np.abs(Lmat(p)@Rmat(conj(q))-M).max()<1e-9
    return p,q
def F(n,v,w):
    B=np.einsum('ikab,a,b->ik',A,v,w); N=sum(n)
    return float(np.sum(np.array(n)*np.log(B**2))-3*N*(np.log(v@v)+np.log(w@w)))
# outward rounded intervals
dn=lambda x: math.nextafter(x,-math.inf); up=lambda x: math.nextafter(x,math.inf)
class I:
    __slots__=('l','h')
    def __init__(s,l,h=None): s.l=l; s.h=l if h is None else h
    def __add__(s,o):
        o=o if isinstance(o,I) else I(o); return I(dn(s.l+o.l),up(s.h+o.h))
    __radd__=__add__
    def __neg__(s): return I(-s.h,-s.l)
    def __sub__(s,o): return s+(-(o if isinstance(o,I) else I(o)))
    def __rsub__(s,o): return I(o)-s
    def __mul__(s,o):
        o=o if isinstance(o,I) else I(o); c=[s.l*o.l,s.l*o.h,s.h*o.l,s.h*o.h]; return I(dn(min(c)),up(max(c)))
    __rmul__=__mul__
    def inv(s):
        assert s.l>0 or s.h<0; return I(dn(1/s.h),up(1/s.l))
    def __truediv__(s,o): return s*(o if isinstance(o,I) else I(o)).inv()
def hess_interval(n,cw,x,rho):
    N=sum(n); X=[I(dn(t-rho),up(t+rho)) for t in x]
    v=[I(1.0)]+X[:3]; w=[]; t=3
    for b in range(4):
        if b==cw: w.append(I(1.0))
        else: w.append(X[t]); t+=1
    vi=[1,2,3]; wi=[b for b in range(4) if b!=cw]   # free coordinates: v_1..v_3, then w_b for b != cw
    H=[[I(0.0) for _ in range(6)] for _ in range(6)]
    for i in range(3):
        for k in range(4):
            Bv=[sum((A[i,k,a,b]*w[b] for b in range(4)),I(0.0)) for a in range(4)]
            Bw=[sum((A[i,k,a,b]*v[a] for a in range(4)),I(0.0)) for b in range(4)]
            B=sum((v[a]*Bv[a] for a in range(4)),I(0.0)); iB=B.inv()
            g=[Bv[a]*iB for a in vi]+[Bw[b]*iB for b in wi]
            for r in range(6):
                for s in range(6):
                    cross=0.0
                    if r<3 and s>=3: cross=A[i,k,vi[r],wi[s-3]]
                    if r>=3 and s<3: cross=A[i,k,vi[s],wi[r-3]]
                    H[r][s]=H[r][s]+2*n[k]*(cross*iB-g[r]*g[s])
    for vec,idx,off in ((v,vi,0),(w,wi,3)):
        s2=sum((vec[a]*vec[a] for a in range(4)),I(0.0)); is2=s2.inv()
        for r in range(3):
            for s in range(3):
                term=-4*(vec[idx[r]]*vec[idx[s]])*is2*is2
                if r==s: term=term+2*is2
                H[off+r][off+s]=H[off+r][off+s]-3*N*term
    return H
def concave_on_cube(n,cw,x,rho):
    Hc=hess_interval(n,cw,x,0.0); Hc=np.array([[(e.l+e.h)/2 for e in row] for row in Hc])
    H=hess_interval(n,cw,x,rho)
    rad=np.array([[max(abs(H[r][s].h-Hc[r,s]),abs(H[r][s].l-Hc[r,s])) for s in range(6)] for r in range(6)])
    lam=np.linalg.eigvalsh((Hc+Hc.T)/2)
    return lam[-1]+np.sqrt((rad**2).sum())+1e-9*np.abs(lam).max(), lam
def orbit(N):
    _,D,n=config(N); n=list(n)
    rows=[]
    for P in itertools.permutations(range(3)):
        for sg in itertools.product((1,-1),repeat=3):
            R=np.zeros((3,3))
            for i in range(3): R[i,P[i]]=sg[i]
            rows.append(R)
    cols=[]
    for P in itertools.permutations(range(4)):
        if any(n[P[k]]!=n[k] for k in range(4)): continue
        for sg in itertools.product((1,-1),repeat=4):
            C=np.zeros((4,4))
            for k in range(4): C[P[k],k]=sg[k]
            cols.append(C)
    pts=[]
    for R in rows:
        for C in cols:
            p,q=pq_of_D(R@D@C); pts.append((p,q))
    return n,D,pts
def charts(pts,rho):
    c=math.sqrt(2)-1; out=[]
    for p,q in pts:
        for sp in (1,-1):
            pp=sp*p
            if pp[0]<=1e-12: continue
            v=pp/pp[0]
            # keep if the rho-cube around v meets the chart domain of bbcert.c
            if np.abs(v[1:]).max()>c+rho: continue
            if np.sum(np.maximum(np.abs(v[1:])-rho,0))>1: continue
            for cw in range(4):
                if abs(q[cw])<1e-12: continue
                w=q/q[cw]; wf=np.delete(w,cw)
                if np.abs(wf).max()>1+rho: continue
                out.append((cw,tuple(np.round(np.concatenate([v[1:],wf]),12))))
    return sorted(set(out))
if __name__=="__main__":
    N=int(sys.argv[1]); rho=float(sys.argv[2])
    n,D,pts=orbit(N)
    fstar=float(np.sum(np.array(n)*np.log(D**2)))
    cub=charts(pts,rho)
    pts_out=charts(pts,0.05)
    worst=-1e9; lmin=1e9
    for cw,x in cub:
        v=np.array([1,*x[:3]]); w=np.insert(np.array(x[3:]),cw,1.0)
        assert abs(F(n,v,w)-fstar)<1e-9
        b,lam=concave_on_cube(n,cw,x,rho); worst=max(worst,b); lmin=min(lmin,-lam[-1])
    with open("cubes_%d.txt"%N,"w") as f:
        for cw,x in pts_out: f.write("%d %s\n"%(cw," ".join("%.17g"%t for t in x)))
    print("N=%d weights %s fstar %.15f orbit points %d in the charts %d (with margin 0.05)"%(N,n,fstar,len(pts),len(pts_out)))
    print("largest Hessian eigenvalue bound on the cubes %.4g (must be < 0), smallest |eigenvalue| at centers %.4g"%(worst,lmin))
