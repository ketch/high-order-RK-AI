"""Builds diagonally implicit systems from the sequences of dsearch.py, stage by stage with Lemma 2, and joins them.  python3 dbuild.py PMIN PMAX  (linear problems)"""
from dsearch import *; from joining import join; import glob
HERE=os.path.dirname(os.path.abspath(__file__))
def sequences(q=0):
    T={}
    for l in open(os.path.join(HERE,f'dseq_{q}.jsonl')):
        r=json.loads(l); k=(r['reuse'],r['K'])
        if k not in T or r['added']<T[k]['added']: r['seq']=[tuple(m) for m in r['seq']]; T[k]=r
    return T
def run(s,UR,UG,seq,K):
    """carries out the moves; returns the spaces"""
    for m in seq:
        used=tuple(s.c); det_=None
        if m[0]=='F': assert m[1]==K and len(UR[K])==m[2] and not any(len(UG[j]) for j in UG if j<K); break
        if m[0] in ('S','C','H'):
            for R2,G2,mm,_,d in dmoves(UR,UG,min(j for j in UG if len(UG[j])),K,s.rnd,used,max(s.vmin-1,1)):
                if mm==m: det_=d; break
        elif m[0]=='E':
            for x,X,k in G.pairs(UR,UG,m[1],s.rnd,used):
                if x in used or X in used: continue
                o=m[1]; t=min(o+1,K); det_=[(x,0,o,G.integral(X,o+1)),(X,0,t,powers(X,t+1))]; R2,G2=apply(apply(UR,o,det_[0][3]),t,det_[1][3]),apply(apply(UG,o,det_[0][3]),t,det_[1][3]); break
        else:
            for R2,G2,(xs,Fs,k),_ in G.layers(UR,UG,m[0],m[1],m[2],s.rnd,True,True,used):
                if k==m[3]: det_=[(x,0,o,nu) for x,(o,nu) in zip(xs,Fs)]; break
        if det_ is None: raise Fail("move %s not possible"%(m,))
        prev=None
        for x,kap,o,nu in det_: prev=s.stage(x,kap,o,nu,(-prev)%P if prev is not None and m[0] not in ('S','C','E') else None)
        UR,UG=R2,G2
    return UR,UG
def linear_system(K,seq,seed,finish=True):
    """system admissible at K (first stage explicit)"""
    s=Sys(400,seed); s.first(0); UR,UG,_=initial(0,K,0,s.rnd); UR,UG=run(s,UR,UG,seq,K)
    if finish:
        while len(UR[K]): nu=rvec(s.rnd,K+1); s.stage(new_node(s),0,K,nu); UR=apply(UR,K,nu)
    return s
def new_node(s):
    while True:
        x=s.rnd.randrange(2,P)
        if x not in s.c: return x
def attempt(f,seeds=range(1,300)):
    bad={}
    for sd in seeds:
        try: return f(sd),sd
        except Fail as e: bad[str(e)]=bad.get(str(e),0)+1
    raise Exception(("no construction",bad))
if __name__=="__main__":
    T=sequences()
    for p in range(int(sys.argv[1]),int(sys.argv[2])+1):
        e2=(p-2)//2; e1=p-2-e2; f=lambda e,sd:linear_system(e,T[0,e]['seq'],sd).matrix() if e else np.zeros((1,1),dtype=DT)
        def g(sd):
            h1,h2=random.Random(sd).randrange(1,P),random.Random(sd+7777).randrange(1,P); return join(f(e1,sd)*h1%P,f(e2,sd+500)*h2%P,p)
        (A,b),sd=attempt(g); o=linear_order(A,b,p); d=np.diag(A); assert o==p
        print("p %d stages %d (%d+%d), implicit stages %d, linear order %d, seed %d"%(p,len(A),e1,e2,(d!=0).sum(),o,sd),flush=True)
