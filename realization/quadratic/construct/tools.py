"""Exact arithmetic modulo a prime P < 2^31: layers (NOTES.md, Section 2), joining (Section 4), and tests from the definitions.
P is a prime = 3 mod 4 that contains the irrational numbers of the methods of Cooper-Verner and Stepanov."""
import sys,os,random
sys.dont_write_bytecode=True
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.join(HERE,'../../..')
sys.path.insert(0,os.path.join(ROOT,'realization/checks'))
from lib import sqrt_mod,cooper_verner,butcher67
import sympy
def _prime():
    P=2**31-1
    while True:
        P-=4
        if P%4!=3 or not sympy.isprime(P): continue
        r3,r7=sqrt_mod(3,P),sqrt_mod(7,P)
        if r3 is None or r7 is None: continue
        al=sqrt_mod((7+2*r7)*pow(21,-1,P),P); be=sqrt_mod((7-2*r7)*pow(21,-1,P),P)
        if al is None or be is None: continue
        if (al*be*21-r3*r7)%P: be=P-be
        assert (al*be*21-r3*r7)%P==0
        return P,(r3,r7,al,be)
P,_ROOTS=_prime()
I64=np.int64
inv=lambda x:pow(int(x)%P,-1,P)
def arr(M): return np.array(M,dtype=I64)
def mul(A,X):                                      # matrix product mod P, through doubles below 2^53
    A=np.asarray(A,dtype=I64); X=np.asarray(X,dtype=I64)
    hi=(A>>16).astype(float); lo=(A&0xffff).astype(float); Xh=(X>>16).astype(float); Xl=(X&0xffff).astype(float)
    f=lambda M:np.fmod(M,P).astype(I64)
    m=f(hi@Xl+lo@Xh); return ((((f(hi@Xh)<<16)%P+m)%P<<16)%P+f(lo@Xl))%P
def rsum(M): return arr([int(sum(map(int,r))%P) for r in M])
def rref(M,ncol=None):
    M=M.copy()%P; piv=[]; r=0
    for j in range(M.shape[1] if ncol is None else ncol):
        if r==len(M): break
        nz=np.nonzero(M[r:,j])[0]
        if not len(nz): continue
        q=r+int(nz[0]); M[[r,q]]=M[[q,r]]; M[r]=M[r]*inv(M[r,j])%P
        f=M[:,j].copy(); f[r]=0; i=np.nonzero(f)[0]
        if len(i): M[i]=(M[i]-f[i,None]*M[r][None,:])%P
        piv.append(j); r+=1
    return M,piv
def solve_left(G,T):
    """Y with Y G = T; asserts that it exists."""
    n=len(G); M,piv=rref(np.concatenate([G.T,T.T],1),n); r=len(piv)
    assert not M[r:,n:].any(),"functional not available"
    Y=np.zeros((len(T),n),dtype=I64)
    for i,j in enumerate(piv): Y[:,j]=M[i,n:]
    return Y
def rank(M): return len(rref(M)[1])
# ---------- tests from the definitions -------------------------------------------------
def stacked(A,k,z=None,c=None):
    """Rows (w(A,C)z | coefficients of w(J,t)1), a basis for |w| <= j, j = 0..k. Uses only A (then c = A1, z = 1) or a given z,c."""
    n=len(A); assert not np.triu(A).any()
    if c is None: c=rsum(A)
    z=np.ones(n,dtype=I64) if z is None else z
    w=k+1; iv=arr([0]+[inv(d) for d in range(1,w+1)])
    new=np.zeros((1,n+w),dtype=I64); new[0,:n]=z; new[0,n]=1; R,piv=rref(new); new=R; out=[(R,piv)]
    for j in range(1,k+1):
        x,q=new[:,:n],new[:,n:]; Jq=np.zeros_like(q); Jq[:,1:]=q[:,:-1]*iv[1:w]%P; tq=np.zeros_like(q); tq[:,1:]=q[:,:-1]
        V=np.concatenate([np.concatenate([mul(A,x.T).T,Jq],1),np.concatenate([x*c%P,tq],1)])
        V=(V-mul(V[:,piv],R))%P; V,p2=rref(V); V=V[:len(p2)]
        R=(R-mul(R[:,p2],V))%P if len(p2) else R; R=np.concatenate([R,V]); piv=piv+p2; new=V; out.append((R,piv))
    return out
def profile(A,k,z=None,c=None):
    """[(dim E_j, admissible at j)] for j = 0..k"""
    n=len(A); return [(len([p for p in piv if p<n]),all(p<n for p in piv)) for R,piv in stacked(A,k,z,c)]
def check_order(A,b,k):
    """all caterpillar conditions |w| <= k for (A,b), c = A1: b x = integral of q over [0,1] on the stacked basis"""
    n=len(A); R,_=stacked(A,k)[-1]; h=arr([inv(d+1) for d in range(k+1)])
    return not ((mul(R[:,:n],b[:,None])-mul(R[:,n:],h[:,None]))%P).any()
def coefficient_rows(A,e,z=None,c=None):
    """B with B x = coefficients of the polynomial of x on E_e (exists iff A is admissible at e)"""
    n=len(A); R,piv=stacked(A,e,z,c)[-1]; return solve_left(R[:,:n].T,R[:,n:].T)
def compress(A,e):
    """earliest independent rows of X_e; returns a matrix of size dim E_e with the same words up to length e"""
    n=len(A); X=stacked(A,e)[-1][0][:,:n].T; _,rows=rref(X.T); L=solve_left(X[rows],X)     # X = L X[rows]
    B=mul(A[rows],L); assert not np.triu(B).any(); return B
def known(name):
    """exact methods modulo P: butcher (order 6, 7 stages), cv (8, 11), stepanov (10, 15)"""
    q=lambda n,d=1:n%P*inv(d)%P
    if name=='butcher':
        from fractions import Fraction as Fr
        return arr([[q(Fr(x).numerator,Fr(x).denominator) for x in r] for r in butcher67()[0]])
    if name=='cv': return arr([[int(x)%P for x in r] for r in cooper_verner(_ROOTS[0]*_ROOTS[1]%P,q)[0]])
    assert name=='stepanov'
    r3,r7,al,be=_ROOTS; g=[1,r3,r7,r3*r7,al,be,r7*al,r7*be]
    v=[sum(int(x)*y for x,y in zip(l.split()[:8],g))*inv(int(l.split()[8]))%P for l in open(os.path.join(ROOT,'data/stepanov15_order10.txt')) if l.strip()]
    a=v[30:]; A=[[0]*15 for _ in range(15)]; m=0
    for i in range(1,15):
        for j in range(i): A[i][j]=a[m]; m+=1
    assert all(sum(r)%P==x for r,x in zip(A,v[:15])); return arr(A)
def base(key):
    """key = 'one' (a single stage) or 'name@K': the known method compressed at K"""
    if key=='one': return np.zeros((1,1),dtype=I64)
    name,K=key.split('@'); return compress(known(name),int(K))
# ---------- layers ---------------------------------------------------------------------
class System:
    """rows: list of (order, values of the functional on t^d for d <= order, row). Order 10^6 stands for all orders (f -> f(0))."""
    INF=10**6
    def __init__(s,A0,e,cap,seed=1):
        s.rnd=random.Random(seed); n=len(A0); s.n=n; s.f=e; s.A=np.zeros((cap,cap),dtype=I64); s.A[:n,:n]=A0
        s.c=np.zeros(cap,dtype=I64); s.c[:n]=rsum(A0); s.used=set(int(x) for x in s.c[:n]); s.layers=[]; s.rows=[]
        B=coefficient_rows(A0,e)
        first=np.zeros(cap,dtype=I64); first[0]=1; s.rows.append((s.INF,arr([1]),first))
        have=0
        for j in range(e+6,e-1,-1):                # rows of order j >= e of the base, highest order first
            R,G=rows_of_order(A0,j)
            for r0,g in zip(R,G):
                s.rows.append((j,g,np.concatenate([r0,np.zeros(cap-n,dtype=I64)])))
                if rank(s.fun(j)[0])<len(s.fun(j)[0]): s.rows.pop()
            s.extra=getattr(s,'extra',[])+[(j,len(s.rows)-1)]
        assert len(s.rows)==e+1
    def fun(s,j):
        """functionals of the rows of order >= j on P_j, and the rows"""
        G=[];R=[]
        for o,f,r in s.rows:
            if o>=j:
                g=np.zeros(j+1,dtype=I64); m=min(len(f),j+1); g[:m]=f[:m]; G.append(g); R.append(r)
        return np.array(G),np.array(R)
    def parent(s,v):
        tau,par=s.f+1,None
        for L in s.layers:
            t=min(L[0]+1,v)
            if L[1]>=v-1 and t>tau: tau,par=t,L
        return tau,par
    def add_layer(s,v,kmax):
        """virtual top v; real top as large as the earlier layers allow (and <= kmax); v - front stages"""
        f=s.f; tau,par=s.parent(v); tau=min(tau,kmax); rn=lambda:s.rnd.randrange(1,P)
        if par is None: psi=[rn() for _ in range(v+1)]
        else:                                      # psi J = sum of psi_L q_L over the layers L with tau_L >= tau-1, deg q_L = v_L + 1 - v, q_L random
            lam=[0]*v
            for t2,v2,p2 in s.layers:
                if t2>=tau-1 and v2>=v-1:
                    q=[rn() for _ in range(v2+2-v)]; lam=[(lam[d]+sum(qb*int(p2[d+b]) for b,qb in enumerate(q)))%P for d in range(v)]
            psi=[rn()]+[(d+1)*lam[d]%P for d in range(v)]                                  # psi(t^{d+1}) = (d+1) lam(t^d)
        psi=arr(psi); s.layers.append((tau,v,psi))
        nodes=[]
        while len(nodes)<v-f:
            x=rn()
            if x not in s.used: s.used.add(x); nodes.append(x)
        fs=[psi]                                   # fs[m] = psi * product of the last m factors (t - x)
        for x in reversed(nodes): g=fs[-1]; fs.append((g[1:]-x*g[:-1])%P)
        for i,x in enumerate(nodes):
            o=min(f+1+i,tau); phi=fs[v-f-1-i][:o+1]; nxt=fs[v-f-i][:o]
            G,R=s.fun(o-1); gJ=arr([int(phi[d+1])*inv(d+1)%P for d in range(o)])
            Y=solve_left(G,np.array([gJ,(-nxt)%P])); g,mp=mul(Y,R)
            n=s.n; m=arr([int(mp[u])*inv(int(s.c[u])-x)%P if mp[u] else 0 for u in range(len(mp))])
            rowA=(g+mul(m[None,:],s.A)[0])%P; z=(int(phi[0])+sum(map(int,m)))%P
            assert z!=0,"z_s = 0"; assert not rowA[n:].any()
            s.A[n]=rowA*inv(z)%P; s.c[n]=x; assert sum(map(int,s.A[n]))%P==x
            r=(-m)%P; r[n]=z; s.rows.append((o,phi,r)); s.n+=1
        while s.f<kmax:
            G,R=s.fun(s.f+1)
            if rank(G)<s.f+2: break
            s.f+=1
        s.rows=[q for q in s.rows if q[0]>=s.f]
        return s
    def matrix(s): return s.A[:s.n,:s.n].copy()
def build(key,e0,vs,k,seed=1):
    """vs: list of (front, v); asserts that the fronts are as predicted by the count"""
    A0=base(key); s=System(A0,e0,len(A0)+sum(v-f for f,v in vs),seed)
    for f,v in vs: assert s.f==f,(s.f,f); s.add_layer(v,k)
    assert s.f==k; return s.matrix()
# ---------- joining --------------------------------------------------------------------
def repair(A,b,z,c):
    """stages with z_s = 0. If an earlier stage q has the same node and z_q != 0, use x_s + x_q instead of x_s (no extra stage).
    Otherwise insert an auxiliary Euler stage q with the node c_s before s and do the same (one extra stage)."""
    s=0
    while s<len(A):
        if z[s]==0:
            q=[i for i in range(s) if c[i]==c[s] and z[i]!=0]
            if not q:
                n=len(A); ix=[i for i in range(n+1) if i!=s]; M=np.zeros((n+1,n+1),dtype=I64); M[np.ix_(ix,ix)]=A; assert z[0]!=0 and c[0]==0
                M[s,0]=int(c[s])*inv(z[0])%P; A=M; b=np.insert(b,s,0); z=np.insert(z,s,1); c=np.insert(c,s,c[s]); q=[s]; s+=1
            q=q[-1]; A[s]=(A[s]+A[q])%P; A[:,q]=(A[:,q]-A[:,s])%P; b[q]=(b[q]-b[s])%P; z[s]=z[q]
        s+=1
    return A,b,z,c
def join(A1,e1,A2t,e2,seed=1):
    """NOTES.md, Theorem 2. A1 admissible at e1, A2t admissible at e2 (both with c = A1). Returns (A,b,k), k = e1+e2+1."""
    rnd=random.Random(seed); n1,n2=len(A1),len(A2t); c1,ct=rsum(A1),rsum(A2t)
    while True:                                    # rescale so that the nodes of the two parts differ
        h1,h2=rnd.randrange(1,P),rnd.randrange(1,P)
        x1=c1*h1%P; x2=(1-ct*h2)%P
        if not set(map(int,x1))&set(map(int,x2)): break
    A1=A1*h1%P; At=A2t*h2%P; B1=coefficient_rows(A1,e1); Bt=coefficient_rows(At,e2)
    A2=At.T[::-1,::-1].copy(); c2=x2[::-1].copy()
    # y(q): column on the second part with b2 u y(q) = <u^,q>, |u| <= e2.  In the variable s = 1-t it is sum_d <s^d,q> Bt_d, reversed.
    from math import factorial as F
    beta=arr([[F(d)%P*F(m)%P*inv(F(d+m+1))%P for m in range(e1+2)] for d in range(e2+1)])   # <(1-t)^d t^m>
    Y=mul(Bt.T[::-1].copy(),beta)                  # n2 x (e1+2)
    up=lambda M:np.concatenate([np.zeros((1,M.shape[1]),dtype=I64),M]); pad=lambda M:np.concatenate([M,np.zeros((1,M.shape[1]),dtype=I64)])
    iv=arr([inv(d+1) for d in range(e1+1)])
    rJ=(up(B1*iv[:,None]%P)-pad(mul(B1,A1)))%P; rt=(up(B1)-pad(B1*x1%P))%P        # J phi - phi A1,  t phi - phi C1
    X=mul(Y,rJ); R=mul(Y,rt)
    # C' = [[C1,0],[R,C2]]: new coordinates y + W x with C2 W - W C1 = R ... (y+Wx)' = R x + C2 y + W C1 x = C2 (y + W x)
    W=arr([[int(R[i,j])*inv(int(c2[i])-int(x1[j]))%P for j in range(n1)] for i in range(n2)])
    X=(X+mul(W,A1)-mul(A2,W))%P
    A=np.zeros((n1+n2,n1+n2),dtype=I64); A[:n1,:n1]=A1; A[n1:,n1:]=A2; A[n1:,:n1]=X
    z=np.concatenate([np.ones(n1,dtype=I64),mul(W,np.ones((n1,1),dtype=I64))[:,0]])
    b2=np.ones(n2,dtype=I64); h=arr([inv(d+1) for d in range(e1+1)])
    b1=(mul(h[None,:],B1)[0]-mul(b2[None,:],W)[0])%P; b=np.concatenate([b1,b2])
    A,b,z,cc=repair(A,b,z,np.concatenate([x1,c2]))
    iz=arr([inv(x) for x in z]); A=(A*z[None,:]%P)*iz[:,None]%P; b=b*z%P
    assert not np.triu(A).any() and (rsum(A)==cc).all()
    return A,b,e1+e2+1
# ---------- rows of higher order of a given system --------------------------------------
def left_null(M):
    """basis of {y : y M = 0}"""
    n,m=M.shape; R,piv=rref(np.concatenate([M,np.eye(n,dtype=I64)],1),m); return R[len(piv):,m:]
def rows_of_order(A,j,z=None,c=None):
    """basis of the rows r with a functional nu on P_j, r w z = nu(w^) for |w| <= j, modulo rows with functional 0: pairs (R,G)"""
    n=len(A); S,_=stacked(A,j,z,c)[-1]; N=left_null(np.concatenate([S[:,:n].T,(-S[:,n:].T)%P]))     # (r,nu)
    G=N[:,n:]; M,piv=rref(np.concatenate([G,N[:,:n]],1),j+1); k=len(piv); return M[:k,j+1:],M[:k,:j+1]
