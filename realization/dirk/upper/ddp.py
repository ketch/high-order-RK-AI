"""Dense order n for nonlinear problems with diagonal entries, by generations: D(n).  python3 ddp.py NMAX WIDTH   (total time at most 45 s; results are stored and reused)"""
from dsearch import *
HERE=os.path.dirname(os.path.abspath(__file__)); BUD=45; T0=time.time()
def load():
    import glob; T={}
    for f in glob.glob(os.path.join(HERE,'dseq_*.jsonl')):
        for l in open(f):
            r=json.loads(l); k=(r['q'],r['reuse'],r['K']); r['seq']=[tuple(m) for m in r['seq']]
            if k not in T or (r['added'],-r['seq'][-1][2])<(T[k]['added'],-T[k]['seq'][-1][2]): T[k]=r
    return T
T=load()
def get(q,r,K):
    if (q,r,K) not in T:
        left=BUD-(time.time()-T0)
        if left<1: sys.exit("time budget used; run again to continue")
        c,h=search(q,K,r,1,0,left)
        if c is None: sys.exit("time budget used in q=%d r=%d K=%d"%(q,r,K))
        rec=dict(q=q,reuse=r,K=K,seed=1,added=c,seq=h); open(os.path.join(HERE,f"dseq_{q}.jsonl"),"a").write(json.dumps(rec)+"\n"); T[q,r,K]=rec
    return T[q,r,K]
if __name__=="__main__":
    NM,width=int(sys.argv[1]),int(sys.argv[2]); D={1:(1,0,[]),2:(2,0,[(1,1)])}
    for n in range(3,NM+1):
        best=None
        for q in range(max(1,(n-1)//2),min(n-1,(n-1)//2+width)+1):
            r=get(q,D[q][1],n-1); w=r['seq'][-1][2]; g=(1 if w>=2 else 0) if q==n-1 else w//2; c=(D[q][0]+r['added'],-g,q)
            if best is None or c<best: best=c
        c,g,q=best; D[n]=(c,-g,D[q][2]+[(q,n-1)]); print(n,c,"reusable",-g,"generations",D[n][2],flush=True); json.dump(D,open(os.path.join(HERE,'ddense_plans.json'),'w'))
