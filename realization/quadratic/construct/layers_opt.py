"""Sequences of layers with few stages (NOTES.md, Section 3). Counting only: the front is f if for i <= f
   sum over layers with tau >= i of (v-i+1) >= i   (generic independence; confirmed for each sequence by check_family.py).
A layer (tau,v) costs v - f stages. Bases: known methods, see BASES. Dijkstra's algorithm; the search starts from base systems (front e0, n0 stages) and, if TAIL is
given and k > TAIL, from the states of plain pipelines whose front is at least k - TAIL (then the result is only an upper bound for the optimum).
Usage: python3 layers_opt.py KMAX [TAIL]   writes sequences.json if TAIL is given"""
import sys,heapq,json
T=lambda m:m*(m+1)//2
def r(i):
    x=0
    while T(x)<i: x+=1
    return x
def pipeline(k): return 1+sum(r(i) for i in range(1,k+1))+T(r(k)-1) if k else 1
# name: (admissible at e0, stages, dimensions of the rows of order e0+1, e0+2, ... without f(0)); from bases.py
BASES={'one':(0,1,()),'butcher@3':(3,6,(1,)),'butcher@4':(3,7,(2,1)),'cv@4':(4,9,(2,)),'cv@5':(4,10,(3,1)),'cv@6':(4,11,(3,2,1)),
 'stepanov@5':(5,12,(3,)),'stepanov@6':(5,13,(4,2)),'stepanov@7':(5,14,(4,3,1)),'stepanov@8':(5,15,(4,3,2,1))}
def start(b,k=10**6):
    """pseudo-layers (j, number of rows of order exactly j, 0): counted, but not used as parents"""
    e0,_,q=BASES[b]; q=q[:max(k-e0,0)]+(0,); return tuple((e0+1+i,q[i]-q[i+1],0) for i in range(len(q)-1) if q[i]>q[i+1])
def step(f,L,v,k):
    tau=f+1
    for t2,v2,real in L:
        if real and v2>=v-1: tau=max(tau,min(t2+1,v))
    M=L+((min(tau,k),v,1),); g=f
    while g<k and sum(v2-g if real else v2 for t2,v2,real in M if t2>=g+1)>=g+1: g+=1
    return g,tuple(sorted(x for x in M if x[0]>g))
def run(sources,k,limit,alt=None):
    """alt: list that receives all sequences of least cost whose last steps differ (one history is kept per state)"""
    best={}; done=set(); pq=[]
    for c,f,L,h in sources: heapq.heappush(pq,(c,-f,L,h))
    n=0
    while pq:
        c,mf,L,h=heapq.heappop(pq); f=-mf
        if f>=k:
            if alt is None: return c,h,n
            if alt and c>alt[0][0]: return alt[0][0],alt[0][1],n
            alt.append((c,h)); continue
        if (f,L) in done: continue
        done.add((f,L)); n+=1
        assert n<limit,"too many states"
        for v in range(f+1,2*k+2):
            g,M=step(f,L,v,k); cc=c+v-f
            if cc<best.get((g,M),10**9) or (g>=k and alt is not None): best[(g,M)]=cc; heapq.heappush(pq,(cc,-g,M,h+((f,v),)))
            if g>=k: break
def pipe_states(b,k,tail):
    out=[]; e0=BASES[b][0]
    for v0 in range(e0+1,2*e0+3):
        f,L,c,h,v=e0,start(b,k),BASES[b][1],(b,),v0
        while f<k and len(h)<400:
            if f>=k-tail: out.append((c,f,L,h))
            g,M=step(f,L,v,k+50); c+=v-f; h+=((f,v),); v+=1; f,L=g,M
    return out
def opt(k,tail=None,limit=10**6,names=None,alt=None):
    BASES={b:v for b,v in globals()['BASES'].items() if names is None or b in names}
    if tail is None or k<=tail: return run([(BASES[b][1],BASES[b][0],start(b,k),(b,)) for b in BASES if BASES[b][0]<=k],k,limit,alt)
    S=[s for b in BASES for s in pipe_states(b,k,tail)]
    S=[(c,f,tuple(sorted((min(t,k),v,x) for t,v,x in L)),h) for c,f,L,h in S if f<k]
    return run(S,k,limit,alt)
SECOND=('one','butcher@3','butcher@4','cv@4','cv@5','cv@6')    # used for the second part (joining with Stepanov's base needs 5 auxiliary stages)
if __name__=="__main__":
    K=int(sys.argv[1]); tail=int(sys.argv[2]) if len(sys.argv)>2 else None; res={}
    for k in range(0,K+1):
        c,h,n=opt(k,tail); c2,h2,_=opt(k,tail,names=SECOND) if k<14 else (c,h,n); assert k<14 or h[0] in SECOND
        res[k]=(c,h[0],h[1:]); res[f"{k}b"]=(c2,h2[0],h2[1:])
        print(k,c,"second part",c2,"pipeline",pipeline(k),"Euler",1+T(k),"states",n,"bases",h[0],h2[0],h[1:] if k<16 else '',flush=True)
    if tail: json.dump(res,open('sequences.json','w'))
