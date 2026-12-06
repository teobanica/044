# the lattice step: for N not a multiple of 4, and n an unbalanced composition of N into 3 or 4 parts,
#   KL(n/N || uniform) > delta_N = -(log Pi_N)/N - 3 log N,
# so that, with phi(w) <= -KL(w || uniform) (from sum_k |D_1k D_2k D_3k| <= 1/2), unbalanced compositions lose.
# Prints N^2 delta_N and N^2 min KL over the unbalanced compositions (the minimum is over the compositions whose
# parts are within 3 of N/4; the others have KL >= 9/(8N^2)*... larger, see the paper), for N up to 2000.
import math
def logPi(N):
    # log of the value Pi_N at T_N, from the closed forms in Section 7
    k,e=divmod(N,4)
    if e==0: return -3*N*math.log(N)
    if e==2:
        M=N//2; return -3*N*math.log(N)+2*(2*M*math.log(M)-(M-1)*math.log(M-1)-(M+1)*math.log(M+1))
    a,b=(k,k+1) if e==1 else (k+1,k); r=math.sqrt(b/N)
    return 3*b*math.log(r*(2-r)/(3*b))+(3*a*math.log((2-r)**4*(1+r)**2/(729*a**3)) if a>0 else 0)
def KL(n):
    N=sum(n); return sum((k/N)*math.log(4*k/N) for k in n if k>0)
def balanced(N):
    k,e=divmod(N,4); return tuple(sorted([k+1]*e+[k]*(4-e),reverse=True))
def near(N,R=3):
    k=N//4; out=set()
    import itertools
    for d in itertools.product(range(-R,R+2),repeat=3):
        n=[k+d[0],k+d[1],k+d[2]]; n.append(N-sum(n))
        if min(n)>=0: out.add(tuple(sorted(n,reverse=True)))
    return out
if __name__=="__main__":
    worst={1:0,2:0,3:0}
    from comps import target
    for N in range(5,40):
        assert abs(logPi(N)-target(N))<1e-8*abs(target(N))
    for N in range(5,20001):
        e=N%4
        if e==0: continue
        delta=-logPi(N)/N-3*math.log(N)
        nb=balanced(N); kl=min(KL(n) for n in near(N) if n!=nb)
        r=kl/delta; worst[e]=r if worst[e]==0 else min(worst[e],r)
        if N<=12 or N%5000==0: print("N=%4d  N^2 delta_N=%.4f  N^2 min KL=%.4f  ratio %.3f"%(N,N*N*delta,N*N*kl,r))
    print("smallest ratio KL/delta, by residue:",{e:round(v,4) for e,v in worst.items()})

def odd_check(Nmax=100000):
    # N odd: KL(n/N) > 3 KL(w_b) for all unbalanced n, using the Hadamard point as a competitor for the balanced weights
    worst=10
    for N in range(5,Nmax+1,2):
        nb=balanced(N); kb=KL(nb); kl=min(KL(n) for n in near(N) if n!=nb)
        worst=min(worst,kl/(3*kb))
    return worst

def explicit_bounds(N=400):
    # the explicit estimates in the proof of Lemma 8.5, valid for N >= 400 (they improve with N)
    import itertools
    out={}
    for e in (1,2,3):
        pats=set()
        for t in itertools.product(range(-4,5),repeat=3):
            d=[x-e/4 for x in t]; d.append(-sum(d))
            if max(abs(x) for x in d)<=13/4+1e-9: pats.add(tuple(sorted(d)))
        S=lambda d: sum(x*x for x in d); Sb=min(S(d) for d in pats); db=[d for d in pats if abs(S(d)-Sb)<1e-12][0]
        lhs=min(2*S(d)-8/(3*N)*sum(x**3 for x in d) for d in pats if abs(S(d)-Sb)>1e-12)
        rhs=4+1/(N//2)**2 if e==2 else 3*(2*Sb+16/(3*N)*sum(abs(x)**3 for x in db))
        out[e]=(lhs,rhs,(13/2)**2/2)
    return out
