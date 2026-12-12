"""Fit each projection of the II-beta line samples separately (uses ChatGPT's interpolation.fit, same data
checks as line_fit.py). Reports, for each projection and point count, the proposed degrees or failure. [M]/[H]"""
import os,sys
os.environ["P"]="1000000007"
sys.path.insert(0,os.path.expanduser("~/rk_o14_round5_runs/src/order14-24/bb/round5"))
from interpolation import fit,np
p=1000000007
rows=[[] for _ in range(5)];seen=set()
for fn in sys.argv[1:]:
    for line in open(fn):
        f=list(map(int,line.split())); assert len(f)==613
        x,*c=f; assert x not in seen; seen.add(x)
        v=0
        for a in c: v=(131*v+a)%p
        for r,val in zip(rows,[x,v,c[-1],c[-2],c[0]]): r.append(val)
d=np.array(rows,dtype=np.uint64)
print("points",len(seen))
for name,k in [("linear_combination",1),("X611",2),("X610",3),("X0",4)]:
    for n in [512,1024,1536,2048,len(seen)-32]:
        r=fit(d[0],d[k],n)
        print(name,n,"fails" if not r else ("degrees",len(r[0])-1,len(r[1])-1),flush=True)
