"""Order-100 rational tableau. Pivot tests take place at P, all formulas lift to Q."""
import argparse
import sys
from math import factorial
from pathlib import Path
from random import Random
import numpy as np
from flint import fmpq, fmpq_mat, nmod, nmod_mat, ctx
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "order50"))
from method import load_predictor, check_predecessors
from moments import Ji, mult, ev, marks, Engine, initial, layer

P = 1000003
NORDER = 49
ctx.threads = 1
exact = False

def red(x):
    if isinstance(x, fmpq):
        return int(x.numerator) * pow(int(x.denominator), -1, P) % P
    return int(x) % P

def scalar(x):
    return fmpq(x) if exact else nmod(red(x), P)

def mat(rows):
    return fmpq_mat(rows) if exact else nmod_mat(rows, P)

def piv(a):
    b = nmod_mat([[red(x) for x in row] for row in a.tolist()], P) if exact else a
    t, r = b.rref()
    return [next(j for j in range(t.ncols()) if t[i,j]) for i in range(r)]

def gains_rank(residual):
    return any(red(t) for t in residual.tolist()[0])

def sub(a, rows, cols):
    return mat([[a[i,j] for j in cols] for i in rows])

def rat(a,b):
    return scalar(fmpq(a,b))

def unit(x):
    assert red(x), "singular specialization"
    return 1/x

def array(a):
    if exact:
        return np.array(a, dtype=object)
    return np.array(a, dtype=np.int64)

def clean(a):
    return a if exact else a % P

def dot(a,b):
    return clean(a @ b)

def vec(a):
    return array([x if exact else int(x) for x in a])

point_values = {}
def point(q):
    q = fmpq(q)
    assert point_values.setdefault(red(q),q)==q
    return scalar(q)

class NoPreparation(Exception): pass

class System:
    def __init__(self, linear):
        self.linear = linear
        self.seed_check = False
        self.x, self.fs, self.k, self.v, self.mask = [], [], [], [], []
        self.size = 500
        typ = object if exact else np.int64
        self.A, self.R = [np.zeros((self.size,self.size), dtype=typ) for _ in range(2)]
        self.z = np.zeros(self.size, dtype=typ)
        self.cache = {}
        self.draw = 0
        self.add(point(0), 65, ev(scalar(0),65), 66, [], [])

    def node(self):
        self.draw += 1
        return point(fmpq(self.draw,1009))

    def add(self,x,k,f,v,g,m):
        i = len(self.x)
        assert len(f)==k+1 and i<self.size
        assert self.linear or 2*v>=k+1
        support = 1<<i
        def mix(move):
            if not move: return self.R[0,:i]*0
            ids, weights = zip(*move)
            assert all(j<i and self.k[j]>=k-1 for j in ids)
            return dot(vec(weights), self.R[list(ids),:i])
        if i and k:
            for move,target in [(g,Ji(f)),(m,mult(f,x))]:
                if move:
                    # Check both predecessor identities on every monomial.
                    weights=mat([[w for j,w in move]])
                    represented=(weights*mat([self.fs[j][:k] for j,w in move])).tolist()[0]
                else:
                    represented=[scalar(0)]*k
                assert represented==target,(i,k)
        gg, mm = mix(g), mix(m)
        for j,w in m:
            assert self.linear or self.v[j]>=v
            support |= self.mask[j]
        for j,y in enumerate(self.x):
            if support >> j & 1:
                if x==y:
                    # Only the certified seed has a repeated node; see its exact support check.
                    assert self.seed_check and not mm[j]
                else:
                    w=unit(x-y)
                    mm[j]=clean(mm[j]*(w if exact else int(w)))
        self.A[i,:i]=clean(gg+dot(mm,self.A[:i,:i]))
        self.R[i,:i]=clean(-mm)
        self.R[i,i]=1
        f0=f[0] if exact else int(f[0])
        self.z[i]=clean(f0+dot(mm,self.z[:i]))
        assert self.linear or red(self.z[i])
        assert clean(dot(self.A[i,:i],self.z[:i])-self.z[i]*(x if exact else int(x)))==0
        self.x.append(x); self.k.append(k); self.fs.append(f); self.v.append(v); self.mask.append(support)
        self.cache = {key:b for key,b in self.cache.items() if key[0]>k or key[1]>v or len(b[0])==key[0]+1}
        return i

    def basis(self,k,v):
        if (k,v) not in self.cache:
            ids=[j for j in range(len(self.x)) if self.k[j]>=k and self.v[j]>=v]
            a=mat([self.fs[j][:k+1] for j in ids])
            ids=[ids[j] for j in piv(a.transpose())]
            b=mat([self.fs[j][:k+1] for j in ids])
            cols=piv(b)
            inv=sub(b,range(len(ids)),cols).inv()
            self.cache[k,v]=ids,b,cols,inv
        return self.cache[k,v]

    def fit(self,target,v):
        ids,b,cols,inv=self.basis(len(target)-1,v)
        assert len(cols)==len(target)
        return list(zip(ids,(mat([target])*inv).tolist()[0]))

    def prep(self,x,k,trials,v,advance=None):
        ids,L,cols,inv=self.basis(k-1,v)
        other=[i for i in range(k) if i not in cols]
        G,M=mat([Ji(t) for t in trials]),mat([mult(t,x) for t in trials])
        rows=range(len(trials))
        wg,wm=(sub(V,rows,cols)*inv for V in (G,M))
        a=[scalar(1)]+[scalar(0)]*(len(trials)-1)
        if other:
            E,F=[sub(V-W*L,rows,other) for V,W in [(G,wg),(M,wm)]]
            C=mat([e+f for e,f in zip(E.tolist(),F.tolist())]).transpose()
            rr=range(2*len(other))
            jj=[j+1 for j in piv(sub(C,rr,range(1,len(trials))))]
            if len(jj)!=len(rr): raise NoPreparation((k,len(ids),len(trials),len(jj)))
            u=-(sub(C,rr,jj).inv()*sub(C,rr,[0]))
            for j,b in zip(jj,u.tolist()): a[j]=b[0]
        w=mat([a])
        f=(w*mat(trials)).tolist()[0]
        if advance is not None:
            _,basis,D,inverse=self.basis(advance,v)
            y=mat([f[:advance+1]])
            residual=y-sub(y,[0],D)*inverse*basis
            if not gains_rank(residual):
                raise NoPreparation("no rank gain")
        g,m=(list(zip(ids,(w*W).tolist()[0])) for W in (wg,wm))
        return self.add(x,k,f,min(v or k+1,k+1),g,m),a

    def coefficients(self,k):
        ids,b,cols,inv=self.basis(k,0)
        assert len(cols)==k+1
        return dot(array(inv.tolist() if exact else [[int(t) for t in r] for r in inv.tolist()]), self.R[ids,:len(self.x)])

def pipeline(s,q,K,v,stop,seed,warm=None):
    """Each suffix polynomial is monic. Integration by parts supplies partial-span predecessors."""
    high=K+12
    rng=Random(seed)
    if warm is None and not s.linear and s.k[-1]==q+1:
        h=q+1
        fs={h:s.fs[-1]}
        for n in range(h+1,high+1):
            fs[n]=[scalar(rng.randrange(1,999))]+[(j+1)*z for j,z in enumerate(fs[n-1])]
    elif warm is None:
        fs={high:[scalar(rng.randrange(1,999)) for _ in range(high+1)]}
        for n in range(high-1,q,-1): fs[n]=Ji(fs[n+1])
        h=q
    else:
        h=warm.rows[-1][0]
        qs={h:warm.rows[-1][1]}
        for n in range(h+1,high+1):
            qs[n]=[fmpq(rng.randrange(1,999))]+[(j+1)*z for j,z in enumerate(qs[n-1])]
        fs={n:list(map(scalar,f)) for n,f in qs.items()}
    stages={} if warm is not None or h==q else {(h,h):(len(s.x)-1,[scalar(1)])}
    front=q
    for n in range(h+1,high+1):
        count=n-front
        nodeqs=[fmpq(i,1009) for i in range(s.draw+1,s.draw+count+1)]
        xs=[s.node() for _ in nodeqs]
        moments=[fs[n]]
        for x in xs[:0:-1]:
            moments.insert(0,mult(moments[0],x))
        if warm is not None and front<h:
            momq=[qs[n]]
            for x in nodeqs[:0:-1]:
                momq.insert(0,mult(momq[0],x))
        pol=[scalar(1)]
        ps={}
        for i in range(n,front,-1):
            ps[i]=pol
            x=xs[i-front-1]
            pol=[a-x*b for a,b in zip([scalar(0)]+pol,pol+[scalar(0)])]
        for i,x,f in zip(range(front+1,n+1),xs,moments):
            if stop(): return
            k=min(i,K)
            f=f[:k+1]
            if k-1<=front:
                g=s.fit(Ji(f),v)
            elif warm is not None and front<h:
                g=[(j,scalar(w)) for j,w in warm.fit(k-1,0,Ji(momq[i-front-1][:k+1]))]
            else:
                g=[]
                der=ps[i]
                for u in range(len(ps[i])):
                    n0=n-1-u
                    a=der[:]
                    for index in range(i-1,n0+1):
                        row,b=stages[n0,index]
                        coef=a[-1]
                        g.append((row,coef))
                        a=[a[h]-coef*b[h] for h in range(len(a)-1)]
                    der=[j*y for j,y in enumerate(der) if j]
            m=s.fit(mult(f,x),v) if i==front+1 else [(last,scalar(1))]
            last=s.add(x,k,f,min(v or k+1,k+1),g,m)
            stages[n,i]=last,ps[i]
            if warm is not None and front<h:
                warm.append(nodeqs[i-front-1],k,momq[i-front-1][:k+1],k+1,[],[])
        while front<K and len(s.basis(front+1,v)[0])==front+2: front+=1
        if front>=h and front+1<K and 0<front+2-len(s.basis(front+1,v)[0])<=1 and not stop():
            # Fill the last missing direction with a row of the highest feasible grade.
            for grade in range(min(n+1,K),front+1,-1):
                deficit=grade-len(s.basis(grade-1,v)[0])
                if 2*deficit>=grade: continue
                x=point(fmpq(s.draw+1,1009))
                T=[[scalar(rng.randrange(1,999)) for _ in range(grade+1)]]
                T += [[scalar(int(i==j)) for j in range(grade+1)] for i in range(grade+1)]
                try: s.prep(x,grade,T,v,advance=front+1)
                except NoPreparation: continue
                s.draw+=1
                while front<K and len(s.basis(front+1,v)[0])==front+2: front+=1
                break
    raise ValueError("pipeline did not finish")

def predictor(path,m,cut):
    base=load_predictor(path)
    check_predecessors(base)
    # Check all coincident-node products over Q on the small opening (Arb encloses Q).
    from tableau import assemble
    assemble(base)
    s=System(False)
    s.seed_check=True
    for j in range(1,len(base.rows)):
        k,f,v=base.rows[j]
        g,mul=base.moves[j]
        s.add(point(base.nodes[j]),k,list(map(scalar,f)),v,
              [(i,scalar(w)) for i,w in g],[(i,scalar(w)) for i,w in mul])
    s.seed_check=False
    ids=marks(base,24)
    assert len(ids)==6
    # Pure evaluation signed rows on the reusable physical stages are available
    # at order 24. The normalized physical derivative is z_i times its derivative.
    for j in ids[1:]:
        assert s.k[j]>=24 and s.v[j]>=25 and len(base.moves[j][1])==0 and s.fs[j][0]==1
    for i in range(7):
        x=point(fmpq(i+1,1031))
        f=ev(x,24)
        s.add(x,24,f,25,s.fit(Ji(f),0),[])
    rng=Random(23)
    while len(s.basis(24,25)[0])<25:
        k=25
        trials=[[scalar(rng.randrange(1,999)) for _ in range(k+1)]]
        trials += [[scalar(int(i==j)) for j in range(k+1)] for i in range(k+1)]
        s.prep(s.node(),k,trials,25)
    K=NORDER-1
    pipeline(s,24,K,25,lambda:len(s.basis(K-1,25)[0])>=K-cut and len(s.basis(K,25)[0])+2*m>=K+1,17)
    print("Forward prefix",len(s.x),flush=True)
    ys=[point(fmpq(j+1,1033)) for j in range(m)]
    E=[ev(y,K) for y in ys]
    T=[Ji(ev(y,K+1)) for y in ys]
    pre={}
    for j in reversed(range(m)):
        pre[j]=s.prep(s.node(),K,[T[j]]+T[:j]+E[:j],25)
    evals=[]
    reps=[]
    for j,y in enumerate(ys):
        h,w=pre[j]
        g={h:scalar(1)}
        for coeff,rep in zip(w[1:j+1],reps):
            for i,t in rep.items(): g[i]=g.get(i,scalar(0))-coeff*t
        for coeff,i in zip(w[j+1:],evals): g[i]=g.get(i,scalar(0))-coeff
        reps.append(g)
        evals.append(s.add(y,K+1,ev(y,K+1),K+2,list(g.items()),[]))
    s.coefficients(K)
    return s,[0]+evals

def copy_opening(s,warm):
    from tableau import assemble
    a,r,z=assemble(warm)
    s.seed_check=True
    for j in range(1,len(warm.rows)):
        k,f,v=warm.rows[j]
        g,m=warm.moves[j]
        s.add(point(warm.nodes[j]),k,list(map(scalar,f)),v,
              [(i,scalar(w)) for i,w in g],[(i,scalar(w)) for i,w in m])
        s.mask[j]=sum(1<<i for i,t in enumerate(r[j]) if not t.is_zero())
    s.seed_check=False

def correction(pool,I,cut):
    s=System(True)
    k=98-NORDER
    warm=Engine(29,linear=True)
    initial(warm, Path(__file__).resolve().parents[1]/"order50"/"initial.json",True)
    for group in [(6,6,1),(6,7,2),(7,7,1),(7,8,2),(8,8,1),(8,9,2),(8,10,3),(9,11,3),(9,12,4)]:
        layer(warm,*group,0)
    copy_opening(s,warm)
    q=next(j for j in range(k) if len(s.basis(j,0)[0])<j+1)-1
    pipeline(s,q,k,0,lambda:len(s.basis(k-1,0)[0])>=k-cut and len(s.basis(k,0)[0])+2*I+1>=k+1,31,warm)
    print("Adjoint prefix",len(s.x),flush=True)
    xs=[point(fmpq(i+1,1039)) for i in range(I)]
    from moments import terminal
    # terminal() operates over Q. All pool nodes are passed as rationals.
    ps=[list(map(scalar,terminal(pool,fmpq(1),k+I)))]
    for x in reversed(xs): ps.insert(0,mult(ps[0],x))
    fs=[ps[0][:k+1]]+[Ji(f[:k+2]) for f in ps[1:]]
    pre={}
    for j in reversed(range(1,I+1)):
        pre[j]=s.prep(s.node(),k,[fs[j]]+fs[:j]+[f[:k+1] for f in ps[1:j]],0)
    last,w=s.prep(s.node(),k,[fs[0]],0)
    reps=[{last:scalar(1)}]
    chain=[]
    for j,x in enumerate(xs,1):
        h,w=pre[j]
        g={h:scalar(1)}
        for coeff,rep in zip(w[1:j+1],reps):
            for i,t in rep.items(): g[i]=g.get(i,scalar(0))-coeff*t
        for coeff,i in zip(w[j+1:],chain): g[i]=g.get(i,scalar(0))-coeff
        reps.append(g)
        last=s.add(x,k+1,ps[j][:k+2],k+2,list(g.items()),[(last,scalar(1))])
        chain.append(last)
    s.coefficients(k)
    return s,terminal_zeros(s,last)

def terminal_zeros(s,last):
    zeros=[j for j in range(len(s.x)) if not (s.mask[last]>>j & 1)]
    observed=[j for j,x in enumerate(s.R[last,:len(s.x)]) if not red(x)]
    assert zeros==observed,(zeros,observed)
    return zeros

def join(s,idx,pool,t):
    # Equations of Theorem E, in unreversed correction order until stacking A.
    n,e=NORDER,98-NORDER
    N,L=len(s.x),len(t.x)
    p=[scalar(x) for x in pool]
    X=[1-x for x in t.x]
    def V(xs,k):
        return array([vec(ev(x,k-1)) for x in xs])
    def marr(M):
        return array([vec(r) for r in M.tolist()])
    def scale(x): return x if exact else int(x)
    def divcol(a,d): return clean(a*scale(unit(scalar(d))))
    H=s.coefficients(n-1)
    B=np.vstack([H[0]*0]+[divcol(row,i+1) for i,row in enumerate(H)])
    z=s.z[:N]
    B=clean(B*z)
    a=clean(s.A[:N,:N]*z)
    for i in range(N): a[i]=divcol(a[i],z[i])
    # Interpolate the discrepancies at existing marks before adding new rows.
    ys=p[:len(idx)]
    lag0=marr(mat([ev(y,len(ys)-1) for y in ys]).inv())
    B[:len(ys)]=clean(B[:len(ys)]+dot(lag0,clean(a[idx]-dot(V(ys,n+1),B))))
    extra=dot(V(p[len(idx):],n+1),B)
    ix=idx+list(range(N,N+len(extra)))
    a=np.pad(np.vstack([a,extra]),((0,0),(0,len(extra))))
    L1=len(a)
    B=np.pad(B,((0,0),(0,len(extra)+L)))
    D=clean(B[1:]*np.arange(1,n+1)[:,None])
    lag=marr(mat([ev(y,len(p)-1) for y in p]).inv())
    F=clean(-dot(V(p,n),D))
    F[np.arange(len(ix)),ix]+=1
    G=clean(-dot(V(X,n),D)-dot(dot(V(X,len(p)),lag),F))
    G[np.arange(L),L1+np.arange(L-1,-1,-1)]+=1
    zeta=[]
    for x,r in zip(X,t.R[L-1,:L]):
        pi=scalar(1)
        for y in p: pi*=x-y
        reflected=1-point_values[red(1-x)]
        assert bool(pi)==(reflected not in pool)
        if pi: zeta.append(scalar(int(r) if not exact else r)*unit(pi))
        else:
            assert not r
            zeta.append(scalar(1))
        assert red(zeta[-1])
    G=clean(G*vec(zeta)[:,None])
    W=dot(array([vec([rat(factorial(i)*factorial(k),factorial(i+k+2)) for k in range(len(p))]) for i in range(e+1)]),lag)
    add=clean(dot(dot(t.coefficients(e).T,W),F)+dot(t.A[:L,:L].T,G))
    top=clean(dot(V(X,n+1),B)+clean(add*vec([unit(z) for z in zeta])[:,None]))
    A=np.vstack([np.pad(a,((0,0),(0,L))),top[::-1]])
    quad=dot(vec([rat(1,k+1) for k in range(len(p))]),lag)
    b=clean(B.sum(axis=0)+dot(quad,F)+dot(t.z[:L],G))
    assert not np.any(np.triu(A))
    c=clean(A.sum(axis=1))
    assert list(c)==list(vec(s.x+p[len(idx):]+X[::-1]))
    powers=c*0+1
    for d in range(101):
        defect=clean((d+1)*dot(b,powers)-1)
        if d<100: assert not defect,(d,defect)
        powers=clean(powers*c)
    assert red(defect)
    print("Predictor",N,"+ evaluations",len(extra),"+ correction",L,"=",len(b),
          "; 101*b*c^100-1 mod",P,"=",red(defect),flush=True)
    return A,b

def main():
    global exact,NORDER
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("seedfile",type=Path)
    ap.add_argument("--rational",action="store_true",help="expand all coefficients over Q")
    ap.add_argument("--output",type=Path)
    ap.add_argument("--forward",nargs=2,type=int,default=[10,9],metavar=("MARKS","CUT"))
    ap.add_argument("--adjoint",nargs=2,type=int,default=[10,9],metavar=("CHAIN","CUT"))
    ap.add_argument("--dense-order",type=int,choices=(49,50),default=49)
    ap.add_argument("--pilot",action="store_true")
    args=ap.parse_args()
    exact=args.rational
    NORDER=args.dense_order
    m,cf=args.forward
    I,ct=args.adjoint
    required=[]
    pool=[fmpq(0)]+[fmpq(j+1,1033) for j in range(m)]
    for trial in range(2):
        ys=pool+required
        ys += [fmpq(j+1,1049) for j in range(NORDER+1-I-len(ys))]
        assert len(set(ys))==len(ys)==NORDER+1-I
        t,zeros=correction(ys,I,ct)
        print("Structural terminal zeros (one-based stage, node)",[(j+1,str(point_values[red(t.x[j])])) for j in zeros],flush=True)
        if all(1-t.x[j] in list(map(scalar,ys)) for j in zeros): break
        assert not trial
        required=[]
        for j in zeros:
            y=1-point_values[red(t.x[j])]
            if y not in pool: required.append(y)
    if args.pilot: return
    s,idx=predictor(args.seedfile,m,cf)
    A,b=join(s,idx,ys,t)
    if args.output:
        with args.output.open("w") as out:
            print("# Order 100. Coefficients", "over Q" if exact else f"modulo {P}",file=out)
            for i,row in enumerate(A):
                for j in range(i):
                    if row[j]: print("a",i+1,j+1,row[j],file=out)
            for i,w in enumerate(b): print("b",i+1,w,file=out)

if __name__=="__main__": main()
