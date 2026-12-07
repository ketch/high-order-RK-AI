"""Matched joining for linear problems (Theorem 3): the second system is fixed first (a part of a sequence of dsearch.py); the first system is searched for
such that its functionals of order j include f -> <v(1-t) f(t)>, v in V(p-1-j), for all j.   python3 msearch.py p SECONDS [seed]
Moves as in dsearch.py, and ('V',o,k): one stage of order o (k = 0 explicit, 1 random diagonal entry, 2 diagonal entry a root, 3 node a root) whose functional is of this form."""
from dbuild import *
from sdirk_matched import pairing
def right_systems(T,seed,kmax):
    """(number of stages, description, system) for all prefixes of the stored sequences, K <= kmax"""
    out=[];seen=set()
    for (_,K),r in sorted(T.items()):
        if K>kmax: continue
        seq=r['seq'][:-1]
        for L in range(len(seq)+1):
            try: s=linear_system(K,seq[:L],seed,False)
            except Fail: continue
            base=s.snap(); w=K+1
            prof=tuple(len(s.space(j)) for j in range(kmax+2))
            if prof in seen: continue
            seen.add(prof); out.append((s.n,(K,L),prof,s))
    return out
def vmoves(U,VV,lo,K,rnd,used):
    for o in range(max(lo,1),min(K,lo+3)+1):
        if not len(U[o]) or not len(VV[o]): continue
        M=mul(VV[o],U[o].T); _,pv=rref(M.T); Vi=VV[o][pv]; al=len(pv)
        if not al: continue
        a=len(U[o-1])
        for kind in (0,1,2,3):
            if a==0 and kind: continue
            x,kap=rnd.randrange(2,P),(0 if kind in (0,3) else rnd.randrange(1,P)); f=lambda x,kap:mul(cond(U,U,o,x,kap),Vi.T)
            if kind>=2:
                if al!=2*a: continue
                pts=list(range(2,a+4)); R=[r for r in simple_roots(interpolate(pts,[det(f(x,y) if kind==2 else f(y,0)) for y in pts]),rnd) if r]
                if kind==3: R=[r for r in R if r not in used]
                if not R: continue
                if kind==2: kap=rnd.choice(R)
                else: x=rnd.choice(R)
            N=null(f(x,kap)) if a else np.eye(al,dtype=DT)
            if not len(N) or x in used: continue
            nu=mul(mul(rvec(rnd,len(N))[None,:],N),Vi)[0]
            if not mul(U[o],nu[:,None]).any(): continue
            V2=apply(U,o,nu); yield V2,V2,('V',o,kind),(x,),[(x,kap,o,nu)]
def target(R,p,K): return {j:pairing(R.space(p-1-j),j+1) if p-1-j<60 else None for j in range(K+1)}
def msearch(R,p,bound,seed,tmax):
    """cheapest first system with fewer than `bound` stages, or None"""
    f=0
    while not len(R.space(f)): f+=1                       # V(f) != 0, V(i) = 0 for i < f
    K=p-1-f
    if K<1: return None
    VV=target(R,p,K); rnd=random.Random(seed); U,_,used=initial(0,K,0,rnd); t0=time.time()
    dims=lambda U:tuple(len(U[j]) for j in sorted(U)); goal=lambda U:tuple(rank(mul(VV[j],U[j].T)) if len(U[j]) and len(VV[j]) else 0 for j in sorted(U))
    key=lambda U:goal(U)+dims(U); k0=key(U); pq=[(1,sum(goal(U)),0,U,(),used)]; seen={k0:1}; cnt=0
    while pq:
        c,_,_,U,h,used=heapq.heappop(pq); g=goal(U)
        if not any(g): return c,h,K
        if time.time()-t0>tmax: return None
        k=key(U)
        if seen.get(k,10**9)<c: continue
        lo=min(j for j in U if g[j]); 
        def allm():
            for m in vmoves(U,VV,lo,K,rnd,used): yield m[0],m[2],m[3]
            for m in moves(U,U,max(1,min(j for j in U if len(U[j]))),K,0,rnd,used,tuple(('S',x[1],0) if x[0]=='V' else x for x in h)): yield m[0],m[2],m[3]
        for U2,m,xs in allm():
            n=stages_of(('S',) if m[0]=='V' else m); cc=c+n
            if cc+max(goal(U2))>=bound: continue          # every stage lowers a rank by at most one
            k2=key(U2)
            if any(c3<=cc and all(x<=y for x,y in zip(k3,k2)) for k3,c3 in seen.items()): continue
            seen[k2]=cc; cnt+=1; heapq.heappush(pq,(cc,sum(goal(U2)),cnt,U2,h+(m,),used+xs))
    return None
if __name__=="__main__":
    p=int(sys.argv[1]); tot=float(sys.argv[2]); seed=int(sys.argv[3]) if len(sys.argv)>3 else 1; assert tot<=50 or 'WS' in os.environ
    T=sequences(); e2=(p-2)//2; N=lambda e:T[0,e]['added']+1 if e else 1; best=N(e2)+N(p-2-e2); t0=time.time(); print("p",p,"plain join",best)
    RS=sorted(right_systems(T,seed+500,p//2+1),key=lambda r:abs(r[0]-best/2)); out=None
    for n2,d,prof,R in RS:
        left=tot-(time.time()-t0)
        if left<0.5: print("time is over"); break
        r=msearch(R,p,best-n2,seed,min(left,tot/8))
        if r: best=n2+r[0]; out=(p,best,r[0],n2,d,r[2],r[1],seed); print(out,flush=True)
    if out: open("mseq.jsonl","a").write(json.dumps(out)+"\n")
