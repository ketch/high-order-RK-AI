"""Builds the methods of order PMIN..PMAX (step) and tests their order with series.py. Appends to results.jsonl. python3 build_large.py PMIN PMAX [STEP]"""
from plans import *
from series import series_order
import time
T=load(); D=json.load(open('dense_plans.json')); a,b=map(int,sys.argv[1:3]); st=int(sys.argv[3]) if len(sys.argv)>3 else 1
for p in range(a,b+1,st):
    t=time.time(); A,w,info=method(p,T,D); t1=time.time(); o=[series_order(A,w,p,s) for s in (1,2)]; assert o==[p,p],o
    c=[int(sum(map(int,r))%P) for r in A]; info.update(distinct_nodes=len(set(c)),zero_weights=int((w==0).sum()))
    print(info,"series order",o,"build %.1f s, test %.1f s"%(t1-t,time.time()-t1),flush=True); open('results.jsonl','a').write(json.dumps(info)+"\n")
