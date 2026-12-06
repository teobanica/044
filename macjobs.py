# job lists for the Mac runs of bbcert: all compositions of N into 3 or 4 parts, 4 charts each, the balanced
# composition (in the order of explicit3.py) with the orbit points of T_N, the others with none; N in increasing order
# usage: python3 macjobs.py NAME N1 N2 ...  -> NAME_jobs.txt and NAME_points.txt (needs cubes_N.txt from cubes.py)
import sys, math
from explicit3 import config
from comps import compositions, target
name=sys.argv[1]; Ns=sorted(int(t) for t in sys.argv[2:])
jobs=[]; pts=[]
for N in Ns:
    T=target(N); _,_,nb=config(N)
    f=T+3*sum(k*math.log(k) for k in nb)
    for cw in range(4): jobs.append("%d %d %d %d %.15f %d %d"%(*nb,f,N,cw))
    for n in compositions(N):
        if n[2]==0 or tuple(sorted(n,reverse=True))==tuple(sorted(nb,reverse=True)): continue
        f=T+3*sum(k*math.log(k) for k in n if k>0)
        for cw in range(4): jobs.append("%d %d %d %d %.15f 0 %d"%(*n,f,cw))
    pts+=["%d %s"%(N,l.strip()) for l in open("cubes_%d.txt"%N)]
open(name+"_jobs.txt","w").write("\n".join(jobs)+"\n")
open(name+"_points.txt","w").write("\n".join(pts)+"\n")
print(name,len(jobs),"jobs",len(pts),"points")
