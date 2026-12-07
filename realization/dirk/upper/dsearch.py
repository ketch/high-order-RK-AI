"""Shortest sequences of moves for diagonally implicit systems, in terms of the polynomial spaces U(j) (NOTES.md, Section 5).
python3 dsearch.py q reuse KMIN KMAX [seed]      appends one JSON line per K to dseq_<q>.jsonl.   q = 0: linear problems
Moves: explicit layers and pairs of ../../nonlinear/build/game.py; and with diagonal entries:
 ('S',o,k)  one stage of order o; k=0 explicit, k=1 diagonal entry random, k=2 diagonal entry a root, k=3 explicit, node a root
 ('C',o,m)  m+1 stages with the functionals J^m f(X), ..., J f(X), f(X) of the orders o, ..., o+m; the first has a diagonal entry kappa and the node X - m kappa, the others are explicit; m = 0, 1, 2
 ('H',o)    two stages of orders o, o+1 with nodes x1, x2 and functionals psi (t-x2), psi; the first has the diagonal entry kappa, and psi J = beta psi (t-x2) with beta = kappa/(kappa+x1-x2)
Dijkstra's algorithm on the vector of dimensions with a heuristic dominance rule: the counts are upper bounds, every sequence is built and tested elsewhere."""
import sys,os; sys.dont_write_bytecode=True
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../nonlinear/build'))
import game as G
from core import *; import json,time,heapq
assert G.P==P
def evJ(X,m,n):
    """functional f -> (J^m f)(X) on P_{n-1}"""
    f=powers(X,n+m)[m:]
    for d in range(n):
        for i in range(1,m+1): f[d]=int(f[d])*int(IV[d+i])%P
    return f
def apply(U,o,nu): return {j:(cut(U[j],nu[:j+1]) if j<=o else U[j]) for j in U}
def cond(UR,UG,o,x,kappa):
    a,b=UR[o-1],UG[o-1]; return np.concatenate([(Jop(a)-kappa*pad(a,o+1))%P,(top(b)-x*pad(b,o+1))%P])
def functional_for(UR,UG,o,x,kappa,rnd):
    """random admissible functional, only if it is not forced to vanish on UG(o)"""
    C=cond(UR,UG,o,x,kappa); N=null(C)
    if not len(N) or not mul(UG[o],N.T).any(): return None
    return mul(rvec(rnd,len(N))[None,:],N)[0]
def useful(U,o,nu): return sum(1 for j in U if j<=o and len(U[j]) and mul(U[j],nu[:j+1][:,None]).any())
def dmoves(UR,UG,lo,K,rnd,used,K0=1):
    """yields (UR,UG,move,nodes,details); details = list of (x,kappa,o,nu)"""
    for o in range(max(lo,K0),min(K,lo+2)+1):
        if o-1 not in UG: continue
        a=max(len(UR[o-1]),len(UG[o-1]))
        for kind in (0,1,2,3):
            if kind==0 and o>lo and a==0: continue
            x,kap=rnd.randrange(2,P),(0 if kind in (0,3) else rnd.randrange(1,P))
            if a==0 and kind: continue
            if kind>=2:                                    # one condition too many: a root, used only if it is the only one
                W=UG[o]; m=len(UR[o-1])+len(UG[o-1])
                if len(W)!=m or len(UR[o])!=len(W): continue
                _,pc=rref(W); pts=list(range(2,a+4)); fun=(lambda y:det(cond(UR,UG,o,x,y)[:,pc])) if kind==2 else (lambda y:det(cond(UR,UG,o,y,0)[:,pc]))
                f=G.strip(interpolate(pts,[fun(y) for y in pts]))
                for r in (used if kind==3 else ()):        # divide out old nodes
                    while len(f)>1 and r and sum(c*pow(int(r),i,P) for i,c in enumerate(f))%P==0: 
                        c=0; q=[0]*(len(f)-1)
                        for i in range(len(f)-1,0,-1): c=(f[i]+c*r)%P; q[i-1]=c
                        f=q
                if len(f)!=2: continue
                y=-f[0]*inv(f[1])%P
                if not y: continue
                if kind==2: kap=y
                else: x=y
            if x in used: continue
            nu=functional_for(UR,UG,o,x,kap,rnd)
            if nu is None: continue
            yield apply(UR,o,nu),apply(UG,o,nu),('S',o,kind),(x,),[(x,kap,o,nu)]
        same=len(UG[o-1])==len(UR[o-1]) and (UG[o-1]==UR[o-1]).all()
        if len(UR[o-1])==1:                                # for m = 0 the row m' is zero, so UG does not matter
            u=UR[o-1]; X=rnd.randrange(2,P); J=[u]
            for _ in range(4): J.append(Jop(J[-1]))
            v=[sum(int(c)*pow(X,i,P) for i,c in enumerate(f[0]))%P for f in J]
            for m in (0,1,2):
                if o+m>K or not v[m] or not v[m+1] or (m and not same): continue
                kap=v[m+1]*inv(v[m])%P; x=(X-m*kap)%P
                if x in used or X in used: continue
                det_=[(x,kap,o,evJ(X,m,o+1))]+[(X,0,o+m-i,evJ(X,i,o+m-i+1)) for i in range(m-1,-1,-1)]
                R,S=UR,UG
                for _,_,oo,nu in det_: R,S=apply(R,oo,nu),apply(S,oo,nu)
                yield R,S,('C',o,m),tuple({x,X}),det_
        if a>=1 and o+1<=K:
            x1,x2,kap=rnd.randrange(2,P),rnd.randrange(2,P),rnd.randrange(1,P); be=kap*inv(kap+x1-x2)%P
            # psi on P_{o+1}; nu1 = psi (t-x2) on P_o. Conditions: nu1(t-x1) on UG(o-1), nu1(J-kappa) on UR(o-1), psi(J) - beta nu1 on UR(o); psi(t-x2) = nu1 by definition
            T=lambda U,x:(top(U)-x*pad(U,U.shape[1]+1))%P
            C=np.concatenate([T(T(UG[o-1],x1),x2),T((Jop(UR[o-1])-kap*pad(UR[o-1],o+1))%P,x2),(Jop(UR[o])-be*T(UR[o],x2))%P]); N=null(C)
            if len(N):
                psi=mul(rvec(rnd,len(N))[None,:],N)[0]; nu1=(psi[1:]-x2*psi[:-1])%P
                if mul(UG[o],nu1[:,None]).any():
                    R,S=apply(apply(UR,o,nu1),o+1,psi),apply(apply(UG,o,nu1),o+1,psi); yield R,S,('H',o),(x1,x2),[(x1,kap,o,nu1),(x2,0,o+1,psi)]
TMAX=int(os.environ.get('NLTMAX','6'))
def stages_of(m):
    if m[0]=='S': return 1
    if m[0]=='C': return m[2]+1
    if m[0]=='H' or m[0]=='E': return 2
    return m[2]
def initial(q,K,reuse,rnd):
    """spaces after the first stage (explicit, node 0) and `reuse` evaluations with error O(h^{q+1})"""
    xs=[rnd.randrange(2,P) for _ in range(reuse)]; UR={};UG={}
    for j in range(max(q-1,0),K+1):
        E=[[1]+[0]*j]+([[pow(x,d,P) for d in range(j+1)] for x in xs] if j<=q else [])
        UG[j]=null(np.array(E,dtype=DT)); UR[j]=UG[j] if j>=q else np.zeros((0,j+1),dtype=DT)
    return UR,UG,(0,)+tuple(xs)
def moves(UR,UG,lo,K,q,rnd,used,h):
    for R,S,m,xs,_ in dmoves(UR,UG,lo,K,rnd,used,max(q,1)): yield R,S,m,xs
    tops=[m[1]+(m[2] if m[0]=='C' else 1 if m[0] in ('E','H') else 0) if isinstance(m[0],str) else m[1] for m in h]
    tmax=max([min(t,K) for t in tops]+[max(q,1)])+1; s=max(lo,q,1)
    for o1 in range(s,min(K,s+1)+1):
        if o1-1 not in UG: continue
        for x in G.pair_moves(UR,UG,o1,rnd,used): yield x
        for tau in range(o1,min(K,o1+TMAX,max(tmax,o1+(o1<4)*2))+1):
            for w in range(max(2,tau-o1+1),tau-o1+4):
                for x in G.layers(UR,UG,o1,tau,w,rnd,True,False,used): yield x
def search(q,K,reuse,seed=1,relax=0,tmax=1e9):
    """relax = B > 0: a state is dropped only if a cheaper one dominates it, or if B states with the same dimensions and no larger cost exist"""
    num={}
    rnd=random.Random(seed); UR,UG,used=initial(q,K,reuse,rnd); dims=lambda U:tuple(len(U[j]) for j in sorted(U)); seen={dims(UG):0}; cnt=0; pq=[(0,sum(dims(UG)),0,UR,UG,(),used)]; t0=time.time()
    while pq:
        c,_,_,UR,UG,h,used=heapq.heappop(pq)
        if UR is None: return c,h
        d=dims(UG)
        if seen.get(d,10**9)<c: continue
        if time.time()-t0>tmax: return None,None
        if not any(d): return c,h
        lo=min(j for j in UG if len(UG[j])); w=len(UR[K])
        if lo==K: cnt+=1; heapq.heappush(pq,(c+w,-w,cnt,None,None,h+(('F',K,w),),None)); 
        for R2,G2,m,xs in moves(UR,UG,lo,K,q,rnd,used,h):
            d2=dims(G2); n=stages_of(m); cc=c+n
            if sum(d)-sum(d2)<n or any((c3<=cc if not relax else c3<cc) and all(x<=y for x,y in zip(d3,d2)) for d3,c3 in seen.items()): continue
            if relax:
                if num.get((d2,cc),0)>=relax: continue
                num[d2,cc]=num.get((d2,cc),0)+1
            seen[d2]=cc; cnt+=1; heapq.heappush(pq,(cc,sum(d2),cnt,R2,G2,h+(m,),used+xs))
if __name__=="__main__":
    q,reuse,k0,k1=map(int,sys.argv[1:5]); seed=int(sys.argv[5]) if len(sys.argv)>5 else 1
    for K in range(k0,k1+1):
        t=time.time(); c,h=search(q,K,reuse,seed); r=dict(q=q,reuse=reuse,K=K,seed=seed,added=c,seq=h,seconds=round(time.time()-t,1)); print(json.dumps(r),flush=True); open(f"dseq_{q}.jsonl","a").write(json.dumps(r)+"\n")
