"""Builds the methods of order PMIN..PMAX and tests all rooted trees up to order min(p+1,NTREE). python3 build_small.py PMIN PMAX NTREE"""
from plans import *
import time
if __name__=="__main__":
    T=load(); D=json.load(open('dense_plans.json')); a,b,N=map(int,sys.argv[1:4])
    for p in range(a,b+1):
        t=time.time(); A,w,info=method(p,T,D,verbose='-v' in sys.argv); t1=time.time(); print(info); f=test_end(A,w,min(p+1,N))
        print("   failing trees by order:",f,"build %.1f s, test %.1f s"%(t1-t,time.time()-t1),flush=True); assert not any(f[:p]) and (p+1>N or f[p])
    for n in range(2,13):                              # dense output: every coefficient of t^d for all trees of order <= n
        plan=dense_plan(n,T,D); (s,g),sd=attempt(lambda x:first_part(plan,x),range(60)); f=test_dense(s.matrix(),s.dense(n-1),n); assert not any(f) and s.n==D[str(n)][0]
        print("dense order",n,"stages",s.n,"reusable stages (with stage 1)",len(g),"least valuation of their errors",min(s.val[i] for i in g[1:]) if len(g)>1 else '',"failing trees",f,flush=True)
