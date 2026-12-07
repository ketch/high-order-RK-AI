"""Shortest sequences of layers and pairs, with exact random instances modulo P (NOTES.md, Section 5).
python3 search.py q reuse KMIN KMAX [seed [BACK]]   appends one JSON line per K to sequences_<q>.jsonl
BACK: start from the sequence stored for KMIN-1, BACK moves before its end.
q: threshold of the generation (0: linear problem); reuse: number of stages of the base, besides stage 1, whose error is O(h^{q+1}).
Dijkstra's algorithm on the dimensions of U_j; a state is dropped if another one with at most the same number of stages has no larger dimension.
This is a heuristic (equal dimensions do not mean equal future), so the counts are upper bounds only. Every sequence used is built and tested elsewhere."""
from game import *
import json,time
TMAX=int(os.environ.get('NLTMAX','7'))   # largest difference of the orders inside one layer
def initial(q,K,reuse,rnd):
    xs=[rnd.randrange(1,P) for _ in range(reuse)]; UR={};UG={}
    for j in range(max(q-1,0),K+1):
        E=[[1]+[0]*j]+([[pow(x,d,P) for d in range(j+1)] for x in xs] if j<=q else [])
        UG[j]=null(np.array(E,dtype=DT)); UR[j]=UG[j] if j>=q else np.zeros((0,j+1),dtype=DT)
    return UR,UG,(0,)+tuple(xs)
# search returns (stages added, sequence); the last entry ('F',K,w,a): w stages of order K finish, a = dim U_{K-1} before
def replay(q,K,reuse,seq,seed):
    """states along a sequence found for a smaller K, up to the first move that reaches the old cutoff"""
    for sd in range(seed,seed+50):
        rnd=random.Random(sd); UR,UG,used=initial(q,K,reuse,rnd); c=0; h=(); out=[(c,UR,UG,h,used)]
        for m in seq[:-1]:
            m=tuple(m); L=pair_moves(UR,UG,m[1],rnd,used) if m[0]=='E' else layers(UR,UG,m[0],m[1],m[2],rnd,True,False,used)
            L=[a for a in L if a[2]==m]
            if not L: break
            UR,UG,_,xs=L[0]; used+=xs; c+=m[2]; h+=(m,); out.append((c,UR,UG,h,used))
        if len(h)>=len(seq)*2//3: return out
    raise Exception("replay failed")
def search(q,K,reuse,seed=1,special=True,states=None,warm=None,back=6):
    """warm: sequence for a smaller cutoff K0 = warm[-1][1]; the search then starts only from its last states before the old cutoff matters"""
    if warm is not None:
        K0=warm[-1][1]; R=replay(q,K,reuse,warm,seed); i=next((i for i,m in enumerate(warm[:-1]) if min(m[1],K0)>=K0-1 and m[0]!='E'),len(R)-1); i=min(i,len(R)-1); START=R[max(0,i-back):i+1]
    else: START=None
    rnd=random.Random(seed); UR,UG,used=initial(q,K,reuse,rnd); cnt=0; dims=lambda U:tuple(len(U[j]) for j in sorted(U)); seen={dims(UG):0}
    pq=[(0,sum(dims(UG)),0,UR,UG,(),used)]
    if START: seen={dims(g):c for c,_,g,_,_ in START}; cnt=len(START); pq=[(c,sum(dims(g)),i,r,g,h,u) for i,(c,r,g,h,u) in enumerate(START)]; heapq.heapify(pq)
    while pq:
        c,_,_,UR,UG,h,used=heapq.heappop(pq)
        if UR is None: return c,h
        d=dims(UG)
        if states is not None: states.append((c,d,h))
        if seen.get(d,10**9)<c: continue
        lo=min([j for j in UG if len(UG[j])]+[K+1]); w=len(UR[K]); a=len(UG[K-1]) if K-1 in UG else 0
        if lo>=K-1:
            # singles of order K finish: possible without further condition if U_{K-1}=0; for a=1 the first one has two conditions more
            ok=a==0 or (q==K) or (a==1 and w>=3 and K>=3)
            if ok: cnt+=1; heapq.heappush(pq,(c+w,-w,cnt,None,None,h+(('F',K,w,a),),None))
        tmax=max([min(m[1]+(m[0]=='E'),K) for m in h]+[max(q,1)])+1                # the real top rises by at most one per layer in the sequences of interest
        def moves():
            for o1 in range(max(lo,q,1),min(K,max(lo,q,1)+2)+1):
                if o1-1 not in UG: continue
                if special:
                    for x in pair_moves(UR,UG,o1,rnd,used): yield x
                for tau in range(o1,min(K,o1+TMAX,max(tmax,o1+(o1<4)*2))+1):
                    for w in range(tau-o1+1,tau-o1+4+(o1==1)): 
                        for x in layers(UR,UG,o1,tau,w,rnd,special,False,used): yield x
        for R2,G2,m,xs in moves():
            d2=dims(G2); cc=c+m[2]
            if sum(d)-sum(d2)<m[2] or any(c3<=cc and all(x<=y for x,y in zip(d3,d2)) for d3,c3 in seen.items()): continue
            seen[d2]=cc; cnt+=1; heapq.heappush(pq,(cc,sum(d2),cnt,R2,G2,h+(m,),used+xs))
if __name__=="__main__":
    q,reuse,k0,k1=map(int,sys.argv[1:5]); seed=int(sys.argv[5]) if len(sys.argv)>5 else 1
    warm=None
    if len(sys.argv)>6: warm=[json.loads(l) for l in open(f"sequences_{q}.jsonl")]; warm=[r for r in warm if r['K']==k0-1 and r['reuse']==reuse][-1]['seq']
    for K in range(k0,k1+1):
        t=time.time(); c,h=search(q,K,reuse,seed,warm=warm,back=int(sys.argv[6]) if warm else 0)
        if warm: warm=h
        r=dict(q=q,reuse=reuse,K=K,seed=seed,added=c,seq=h,seconds=round(time.time()-t,1));
        print(json.dumps(r),flush=True); open(f"sequences_{q}.jsonl","a").write(json.dumps(r)+"\n")
