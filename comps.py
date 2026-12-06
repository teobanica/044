# three rows: the compositions n of N into 3 or 4 parts, and the targets T + 3 sum n_k log n_k, with T = log Pi_N the
# conjectured maximum of F = sum log u_ij^2 on V_3(R^N); bbcert.c then shows that each weighted problem stays below
# its target (strictly, for the unbalanced compositions), which gives max F = T modulo the finiteness in Lemma 6.2
# usage: python3 comps.py N  -> prints the bbcert argument lines (weights, target, points file)
import sys, math
from explicit3 import config, closed_form
def compositions(N):
    out=[]
    for a in range(1,N+1):
        for b in range(1,a+1):
            for c in range(0,b+1):
                d=N-a-b-c
                if 0<=d<=c and (c>0 or d==0): out.append((a,b,c,d))
    return out
def target(N):
    return math.log(closed_form(N))-3*N*math.log(N)
if __name__=="__main__":
    N=int(sys.argv[1]); T=target(N); _,_,nb=config(N); nb=tuple(sorted(nb,reverse=True))
    for n in compositions(N):
        if n[2]==0: continue   # at least 3 columns are needed
        f=T+3*sum(k*math.log(k) for k in n if k>0)
        pts="cubes_%d.txt"%N if n==nb else "nopoints.txt"
        print("%d %d %d %d %.15f %s"%(n+(f,pts)))
