"""D(n): stages for dense order n, by generations. python3 dp.py NMAX   (writes dense_plans.json; sequences are stored in sequences_<q>.jsonl)
A generation with threshold q starts from a dense predictor of order q with m reusable stages and ends at front K = n-1 <= 2q+1."""
import sys,json,time
from search import *
from plans import load
T=load()
def get(q,r,K):
    if (q,r,K) not in T:
        t=time.time(); c,h=search(q,K,r); rec=dict(q=q,reuse=r,K=K,seed=1,added=c,seq=h,seconds=round(time.time()-t,1)); open(f"sequences_{q}.jsonl","a").write(json.dumps(rec)+"\n"); T[q,r,K]=rec
    return T[q,r,K]
def gain(seq):
    """number of reusable stages at the end (Lemma C); one stage less is free if U_{K-1} is not 0"""
    _,K,w,a=seq[-1]; return (w-min(a,1))//2
if __name__=="__main__":
    NM=int(sys.argv[1]); width=int(sys.argv[2]) if len(sys.argv)>2 else 3; D={1:(1,0,[]),2:(2,0,[(1,1)])}
    for n in range(3,NM+1):
        best=None
        for q in range(max(2,(n-1)//2),min(n-1,(n-1)//2+width)+1):
            r=get(q,D[q][1],n-1); g=1 if q==n-1 and r['seq'][-1][2]>=2 else 0 if q==n-1 else gain(r['seq']); c=(D[q][0]+r['added'],-g,q)
            if best is None or c<best: best=c
        c,g,q=best; D[n]=(c,-g,D[q][2]+[(q,n-1)]); print(n,c,"reusable",-g,"generations",D[n][2],flush=True)
        json.dump(D,open('dense_plans.json','w'))
