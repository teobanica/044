# exact Weingarten integrals over O_n (small k), and the Gaussian-conditioning formula
from fractions import Fraction as F
from itertools import product
import sys

def pairings(s):
    if not s: yield []; return
    a=s[0]
    for i in range(1,len(s)):
        rest=s[1:i]+s[i+1:]
        for p in pairings(rest): yield [(a,s[i])]+p

def loops(p,q,m):
    adj={i:[] for i in range(m)}
    for x,y in p+q: adj[x].append(y); adj[y].append(x)
    seen=set(); c=0
    for i in range(m):
        if i in seen: continue
        c+=1; st=[i]
        while st:
            v=st.pop()
            if v in seen: continue
            seen.add(v); st+=adj[v]
    return c

def inv(M):
    n=len(M); A=[row[:]+[F(int(i==j)) for j in range(n)] for i,row in enumerate(M)]
    for c in range(n):
        piv=next(r for r in range(c,n) if A[r][c]!=0); A[c],A[piv]=A[piv],A[c]
        pv=A[c][c]; A[c]=[x/pv for x in A[c]]
        for r in range(n):
            if r!=c and A[r][c]!=0:
                f=A[r][c]; A[r]=[x-f*y for x,y in zip(A[r],A[c])]
    return [row[n:] for row in A]

_cache={}
def W(k,n):
    if (k,n) not in _cache:
        P=list(pairings(list(range(2*k))))
        G=[[F(n)**loops(p,q,2*k) for q in P] for p in P]
        _cache[(k,n)]=(P,inv(G))
    return _cache[(k,n)]

def I_wg(a,n):
    il=[];jl=[]
    for i,row in enumerate(a):
        for j,e in enumerate(row): il+=[i]*e; jl+=[j]*e
    m=len(il)
    if m%2: return F(0)
    P,Wm=W(m//2,n)
    ok=lambda p,idx: all(idx[x]==idx[y] for x,y in p)
    L=[x for x,p in enumerate(P) if ok(p,il)]; R=[y for y,p in enumerate(P) if ok(p,jl)]
    return sum(Wm[x][y] for x in L for y in R)
