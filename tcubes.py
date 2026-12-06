# (c') for the large N argument: for every orbit point P of the Hadamard point in the charts (cubes_4.txt), the nearest
# image of T_N in the same chart is at sup-distance d_N from P; prints N*d_N, which stabilizes, so that d_N < 0.02 for N > 400
import sys, numpy as np
from cubes import orbit, charts
P=[(int(l.split()[0]),np.array(list(map(float,l.split()[1:])))) for l in open('cubes_4.txt')]
def dist(N):
    n,D,pts=orbit(N); C=charts(pts,0.05); worst=0
    for cw,x in P:
        best=min(np.abs(np.array(y)-x).max() for c,y in C if c==cw)
        worst=max(worst,best)
    return worst
if __name__=="__main__":
    for N in [401,402,403,405,1001,1002,1003,10001,10002,10003,100001,100002,100003]:
        d=dist(N); print("N=%6d  max over P of the distance to T_N images: %.6f   N*d = %.4f"%(N,d,N*d))

def scan(N0=401,N1=2000):
    worst=0
    for N in range(N0,N1+1):
        if N%4: worst=max(worst,N*dist(N))
    return worst
