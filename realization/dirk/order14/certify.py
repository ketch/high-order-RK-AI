"""Interval proof (mpmath.iv) that the reduced system for order 14, 20 stages, linear problems has a real zero near zero_lin.txt, and that the
joined tableau is an ordinary one. The equations are set up again here (NOTES, Section 4); nothing is imported. usage: certify.py zero_lin.txt [shift|form]"""
import sys, ast
from mpmath import mp, mpf, iv, nstr
DPS=150; mp.dps=DPS; iv.dps=DPS; RAD=mpf(10)**-60; N=8
MODE=sys.argv[2] if len(sys.argv)>2 else ''
class D:      # interval with derivative (list of intervals)
    __slots__=('v','g')
    def __init__(s,v,g=None): s.v=v; s.g=g
    def __add__(a,b):
        b=b if isinstance(b,D) else D(iv.mpf(b)); return D(a.v+b.v,a.g if b.g is None else b.g if a.g is None else [x+y for x,y in zip(a.g,b.g)])
    __radd__=__add__
    def __neg__(a): return D(-a.v,None if a.g is None else [-x for x in a.g])
    def __sub__(a,b): return a+(-b)
    def __rsub__(a,b): return (-a)+b
    def __mul__(a,b):
        if not isinstance(b,D): b=D(iv.mpf(b))
        v=a.v*b.v
        if a.g is None and b.g is None: return D(v)
        if a.g is None: return D(v,[a.v*y for y in b.g])
        if b.g is None: return D(v,[x*b.v for x in a.g])
        return D(v,[x*b.v+a.v*y for x,y in zip(a.g,b.g)])
    __rmul__=__mul__
    def inv(a):
        assert not (a.v.a<=0<=a.v.b),'division by an interval containing 0'
        w=1/a.v; return D(w,None if a.g is None else [-x*w*w for x in a.g])
    def __truediv__(a,b): return a*(b.inv() if isinstance(b,D) else D(iv.mpf(1)/b))
    def __rtruediv__(a,b): return a.inv()*b
    def isz(a): return a.v.a==0==a.v.b and (a.g is None or all(x.a==0==x.b for x in a.g))
mid=lambda x: abs((mpf(x.v.a)+mpf(x.v.b))/2); Z=lambda k=0: D(iv.mpf(k)); Q=lambda a,b: D(iv.mpf(a)/b)
def nonzero(x,what): 
    assert not (x.v.a<=0<=x.v.b),('contains 0',what); NZ.append((min(abs(mpf(x.v.a)),abs(mpf(x.v.b))),what))
NZ=[]
def solve(M,R):
    """M x = r for the columns of R (Gauss-Jordan, pivots by midpoint; a pivot containing 0 raises): proves M nonsingular"""
    n=len(M); W=[M[i][:]+R[i][:] for i in range(n)]
    for c in range(n):
        k=max(range(c,n),key=lambda i:mid(W[i][c])); W[c],W[k]=W[k],W[c]; f=W[c][c].inv(); W[c]=[x*f for x in W[c]]
        for i in range(n):
            if i!=c and not W[i][c].isz(): g=W[i][c]; W[i]=[x-g*y for x,y in zip(W[i],W[c])]
    return [w[n:] for w in W]
def dot(a,b):
    s=Z()
    for x,y in zip(a,b):
        if not (x.isz() or y.isz()): s=s+x*y
    return s
J=lambda u:[Z()]+[u[i]/(i+1) for i in range(N)]
T=lambda u:[Z()]+u[:-1]
lc=lambda a,u,b,v:[a*x+b*y for x,y in zip(u,v)]
mono=lambda k:[Z(int(i==k)) for i in range(N+1)]
I=lambda j:[mono(k) for k in range(1,j+1)]
def cut(U,nu,choice):
    v=[dot(nu,u) for u in U]; k=max(range(len(v)),key=lambda i:mid(v[i])); f=v[k].inv()
    return [lc(Z(1),u,-(v[i]*f),U[k]) for i,u in enumerate(U) if i!=k]
def functional(S,j,zero=()):
    """nu on t P_{j-1} vanishing on the j-1-len(zero) vectors S and on the coordinates in zero; one coordinate is set to 1"""
    rows=[s[1:j+1] for s in S]+[[Z(int(i==k-1)) for i in range(j)] for k in zero]; assert len(rows)==j-1
    # free coordinate: the one whose complement has the best pivots (tried at midpoints)
    best=None
    for f in range(j):
        M=mp.matrix(j-1,j-1)
        for a in range(j-1):
            for q,b in enumerate([i for i in range(j) if i!=f]): M[a,q]=(mpf(rows[a][b].v.a)+mpf(rows[a][b].v.b))/2
        d=abs(mp.det(M)) if j>1 else mpf(1)
        if best is None or d>best[0]: best=(d,f)
    f=best[1]; idx=[i for i in range(j) if i!=f]; x=solve([[r[b] for b in idx] for r in rows],[[-r[f]] for r in rows])
    nu=[Z()]*(N+1); nu[f+1]=Z(1)
    for b,q in zip(idx,x): nu[b+1]=q[0]
    return nu
S=lambda U,ka,x:[lc(Z(1),J(u),-ka,u) for u in U]+[lc(Z(1),T(u),-x,u) for u in U]
def half(p):
    """p = th, xi, ka5, x6, ka7, x7, ka9, x5, x8, x9. Returns U6, U7, the three equations and the moves (order, ka, x, nu)."""
    th,xi,ka5,x6,ka7,x7,ka9,x5,x8,x9=p; eq=[]
    m=[Z(1)]
    for j in range(1,5): m.append(xi*m[-1]/(j+1-th))
    s3=[Z()]+[m[j-1]*int(mp.factorial(j)) for j in range(1,6)]+[Z()]*(N-5); mv=[(5,Z(),xi,s3)]
    s2=[dot(s3,J(mono(k))) if 1<=k<=4 else Z() for k in range(N+1)]
    U5=cut(I(5),s3,0); U4=cut(cut(I(4),s3,0),s2,0); k=max(range(1,6),key=lambda i:mid(s3[i])); s=S(U4,ka5,x5)
    nu=functional([s[0],s[1],s[2]],5,(k,)); eq.append(dot(nu,s[3])); mv.append((5,ka5,x5,nu)); U4=cut(U4,nu,0); U5=cut(U5,nu,0)
    s=S(U5,Z(),x6)                                   # 6 vectors, rank 5 by the relation that comes from U4=<u>
    u=U4[0]; Ju=J(u)                                 # (t-x)Ju is in J U5: leave out the multiple of Ju among the (t-x)w
    W=complement(U5,Ju); nu=functional([J(w) for w in U5]+[lc(Z(1),T(w),-x6,w) for w in W],6); nonzero(dot(nu,u),'nu6(U4)'); mv.append((6,Z(),x6,nu)); n6=nu
    U6=cut(I(6),nu,0); U5=cut(U5,nu,0)
    k=max(range(1,7),key=lambda i:mid(n6[i])); nu=functional(S(U5,ka7,x7),6,(k,)); mv.append((6,ka7,x7,nu)); U6=cut(U6,nu,0); U5=cut(U5,nu,0)
    u=U5[0]; W=complement(U6,J(u)); s=[J(w) for w in U6]+[lc(Z(1),T(w),-x8,w) for w in W]
    nu=functional(s[:6],7); eq.append(dot(nu,s[6])); nonzero(dot(nu,u),'nu8(U5)'); mv.append((7,Z(),x8,nu)); n8=nu; U7=cut(I(7),nu,0); U6=cut(U6,nu,0)
    s=S(U6,ka9,x9); k=max(range(1,8),key=lambda i:mid(n8[i])); nu=functional(s[:5],7,(k,)); eq.append(dot(nu,s[5])); mv.append((7,ka9,x9,nu))
    return cut(U6,nu,0),cut(U7,nu,0),eq,mv
def complement(U,w):
    """w = sum c_i U_i on the solution; drop the U_i with the largest |c_i| (c from the midpoints; c_i != 0 is certified by the pivots later)"""
    m=lambda x:(mpf(x.v.a)+mpf(x.v.b))/2
    A=mp.matrix([[m(u[i]) for u in U] for i in range(1,N+1)]); b=mp.matrix([m(w[i]) for i in range(1,N+1)]); c=mp.lu_solve(A,b)
    k=max(range(len(U)),key=lambda i:abs(c[i])); DROP.append((U,w,k)); return [u for i,u in enumerate(U) if i!=k]
DROP=[]
MOM=[[Q(mp.factorial(i)*mp.factorial(k),mp.factorial(i+k+1)) for k in range(2*N)] for i in range(2*N)]        # int (1-t)^i t^k
def B(f,g):
    s=Z()
    for i,a in enumerate(f):
        if a.isz(): continue
        for k,b in enumerate(g):
            if not b.isz(): s=s+a*b*MOM[i][k]
    return s
def entries(U,V): return [[[B(v,h(u)) for u in U] for v in V] for h in (lambda u:u,J,T)]        # X, Y, Z
def system(var):
    p=full(var); a=half(p[:10]); b=half(p[10:]); E=[x for M in entries(a[0],b[0]) for r in M for x in r]; return a[2]+b[2]+[E[i] for i in PICK],a,b
def full(var):
    out=[]; it=iter(var)
    for k in range(20): out.append(next(it) if k in VAR else FIX[k])
    return out
# ---------- centre
txt=open(sys.argv[1]).read().strip().split('\n')[0]; sol=ast.literal_eval(txt)
P0=[]
for h in range(2): q=sol['nodes'][h]; P0+=[mpf(x) for x in sol['p'][7*h:7*h+7]]+[mpf(q[1]),mpf(q[4]),mpf(q[5])]
c8=[1,2,3,5,8,10,11,12]                                                  # columns chosen in build_lin.py (indices in the 14 parameters)
VAR=sorted([i if i<7 else i+3 for i in c8]+[7,8,9,17,18,19]); FIX={k:D(iv.mpf(P0[k])) for k in range(20) if k not in VAR}
def evald(c,r):
    n=len(c); return [D(iv.mpf([x-r,x+r]),[iv.mpf(int(i==k)) for k in range(n)]) for i,x in enumerate(c)]
m=lambda x:(mpf(x.a)+mpf(x.b))/2
import numpy as np, scipy.linalg as sl
c=[P0[k] for k in VAR]; PICK=list(range(12)); e,_,_=system(evald(c,mpf(0))); Jf=np.array([[float(m(g)) for g in x.g] for x in e])
Z0=sl.null_space(Jf[:6]/np.linalg.norm(Jf[:6],axis=1)[:,None]); K=Jf[6:]@Z0; PICK=sorted(int(i) for i in sl.qr(K.T,pivoting=True)[2][:8]); print('pairings used as equations (X,Y,Z entries):',PICK)
def newton(c,steps):
    for it in range(steps):
        e,_,_=system(evald(c,mpf(0))); M=mp.matrix([[m(g) for g in x.g] for x in e]); r=mp.matrix([m(x.v) for x in e]); d=mp.lu_solve(M,r); c=[x-y for x,y in zip(c,d)]
        print(' Newton step',nstr(max(abs(y) for y in d),3),flush=True)
        if max(abs(y) for y in d)<mpf(10)**(-DPS*0.8): break
    return c
c=newton(c,9)
if MODE=='shift': c[0]+=mpf(10)**-50          # negative controls: both must fail
if MODE=='form': MOM[2][2]=MOM[2][2]+D(iv.mpf(mpf(10)**-50))      # after the centre has been computed
# ---------- Krawczyk: K = c - Y f(c) + (1 - Y f'(box)) (box - c)
f0,_,_=system(evald(c,mpf(0))); M=mp.matrix([[m(g) for g in x.g] for x in f0]); Y=M**-1; n=len(c)
NZ.clear(); DROP.clear(); fb,a,b=system(evald(c,RAD)); img=mpf(0); ok=True
for i in range(n):
    s=-sum((iv.mpf(Y[i,k])*f0[k].v for k in range(n)),iv.mpf(0))
    for j in range(n):
        g=iv.mpf(int(i==j))-sum((iv.mpf(Y[i,k])*fb[k].g[j] for k in range(n)),iv.mpf(0)); s+=g*iv.mpf([-RAD,RAD])
    w=max(abs(mpf(s.a)),abs(mpf(s.b))); img=max(img,w); ok&=w<RAD
print('box radius',nstr(RAD,3),'image radius',nstr(img,3),'->','UNIQUE ZERO IN THE BOX' if ok else 'TEST FAILS',flush=True)
if not ok: sys.exit(1)
# ---------- nonvanishing statements in the enclosure of the zero (box without derivatives)
IM=img*2; NZ.clear(); DROP.clear(); pt=full([D(iv.mpf([x-IM,x+IM])) for x in c]); a=half(pt[:10]); b=half(pt[10:])
for U,w,k in DROP:             # w = J(u) lies in U on the solution, with nonzero coefficient c_k
    r=len(U); idx=sorted(range(1,N+1),key=lambda i:0)[:0]
    A=mp.matrix([[m(u[i].v) for i in range(1,N+1)] for u in U]); _,_,pv=sl.qr(np.array([[float(A[i,j]) for j in range(N)] for i in range(r)]),pivoting=True); pv=[int(x)+1 for x in pv[:r]]
    nonzero(solve([[u[i] for u in U] for i in pv],[[w[i]] for i in pv])[k][0],'coefficient of the dropped vector')
def relation(U):
    """U+JU+tU has dimension exactly 5 (it lies in U7): coefficients of the relation"""
    vec=list(U)+[J(u) for u in U]+[T(u) for u in U]; A=np.array([[float(m(v[i].v)) for v in vec] for i in range(1,8)]); best=None
    for d in range(6):
        kp=[i for i in range(6) if i!=d]; rw=[int(x) for x in sl.qr(A[:,kp].T,pivoting=True)[2][:5]]; q=abs(np.linalg.det(A[np.ix_(rw,kp)]))
        if best is None or q>best[0]: best=(q,d,kp,rw)
    _,d,kp,rw=best; x=solve([[vec[k][r+1] for k in kp] for r in rw],[[-vec[d][r+1]] for r in rw]); out=[None]*6; out[d]=Z(1)
    for k,y in zip(kp,x): out[k]=y[0]
    return out
ru,rv=relation(a[0]),relation(b[0]); R=[]          # unknowns X_ij, Y_ij, Z_ij in the order of entries(): i index of V, j of U
for i in range(2):
    r=[Z()]*12
    for j in range(2): r[2*i+j]=ru[j]; r[4+2*i+j]=ru[2+j]; r[8+2*i+j]=ru[4+j]
    R.append(r)
for j in range(2):                                 # <(s g)~,u> = X - Z
    r=[Z()]*12
    for i in range(2): r[2*i+j]=rv[i]+rv[4+i]; r[4+2*i+j]=rv[2+i]; r[8+2*i+j]=-rv[4+i]
    R.append(r)
rest=[k for k in range(12) if k not in PICK]; solve([[r[k] for k in rest] for r in R],[[Z(1)] for r in R]); print('the other four pairings',rest,'vanish too (4x4 matrix nonsingular)')
# ---------- the two halves as systems; every E_{j-1} has full rank on the present stages, so the rows are unique
def closure(A,C,z,K,need):
    """words of length <= K whose columns are a basis on the stages (chosen at midpoints)"""
    n=len(C); E=[(mono(0),z)]; layer=E[:]; G=[]; out=[]
    def add(e):
        v=[float(m(x.v)) for x in e[1]]; M_=np.array(G+[v]); s=np.linalg.svd(M_/np.linalg.norm(M_,axis=1)[:,None])[1]
        if s[-1]>1e-9: G.append(v); out.append(e)
    add(E[0])
    for l in range(K):
        new=[]
        for q,x in layer: new+= [(J(q),[dot(A[i],x) for i in range(n)]),(T(q),[C[i]*x[i] for i in range(n)])]
        for e in new:
            if len(out)<need: add(e)
        layer=new[:64]
    assert len(out)==need,(len(out),need); return out
def build(p,mv,k1,k2):
    th,xi=p[0],p[1]; s3=mv[0][3]; x=[None]+[s3[j]/int(mp.factorial(j)) for j in range(1,6)]; a_=[None]+[x[j+2]-k2*x[j+1] for j in range(1,4)]
    Dt=a_[2]*a_[2]-a_[1]*a_[3]; nonzero(Dt,'Dt'); th1=(a_[2]*a_[2]*2-a_[1]*a_[3]*3)/Dt; xi1=(a_[2]*a_[3]*3-a_[3]*a_[2]*2)/Dt
    t=[None,a_[2]-k1*a_[1],a_[3]-k1*a_[2]]; k0=t[2]/t[1]; F=lambda q:[Z()]+[q[j]*int(mp.factorial(j)) for j in range(1,len(q))]+[Z()]*(N+1-len(q))
    mvs=[(2,k0,k0*2,F(t)),(3,k1,xi1+th1*k1,F(a_)),(4,k2,xi+(th-1)*k2,F([None]+x[2:6]))]+mv; A=[[Z()]]; C=[Z()]
    for j,ka,xx,nu in mvs:
        n=len(C); E=closure(A,C,[Z(1)]*n,j-1,n)
        for q in C: nonzero(q-xx,'node difference in a half')
        r1=[dot(nu,J(P))-ka*dot(nu,P) for P,_ in E]; r2=[-(dot(nu,T(P))-xx*dot(nu,P)) for P,_ in E]
        sol_=solve([col[:] for _,col in E],[[u,v] for u,v in zip(r1,r2)]); g=[s[0] for s in sol_]; mm=[s[1]/(q-xx) for s,q in zip(sol_,C)]
        z=dot(mm,[Z(1)]*n); nonzero(z,'z of a stage in a half')
        new=[(g[i]+dot(mm,[A[k][i] for k in range(n)])-ka*mm[i])/z for i in range(n)]+[ka]; A=[r+[Z()] for r in A]+[new]; C.append(xx)
    return A,C
KS=[D(iv.mpf(x)/100) for x in (5,10,25,30)]; A1,C1=build(pt[:10],a[3],KS[0],KS[1]); A2,C2=build(pt[10:],b[3],KS[2],KS[3])
for x in C1:
    for y in C2: nonzero(x+y-1,'common node of the halves')
# ---------- z2: for each stage i of the right part take u with b2 u = e_i (words of length <= 6); in reflected form the same closure
L=closure(A1,C1,[Z(1)]*10,6,10); Rr=closure(A2,C2,[Z(1)]*10,6,10); co=solve([[Rr[k][1][i] for k in range(10)] for i in range(10)],[[Z(int(i==j)) for j in range(10)] for i in range(10)])
z2=[]
for i in range(10):
    w=[dot([co[k][i] for k in range(10)],[Rr[k][0][d] for k in range(10)]) for d in range(N+1)]        # reflected weight of the row u_i
    y=1-C2[i]; rhs=[[B(w,T(P))-y*B(w,P)] for P,_ in L]; rho=solve([[col[s]*(C1[s]-y) for s in range(10)] for _,col in L],rhs)
    z2.append(B(w,mono(0))-dot([r[0] for r in rho],[Z(1)]*10)); nonzero(z2[-1],'weight b of a right stage')
print('weights b_20, ..., b_11:',[nstr(m(x.v),12) for x in z2]); print('widest enclosure of a weight',nstr(max(mpf(x.v.b)-mpf(x.v.a) for x in z2),3))
by={}
for v,w in NZ: by[w]=min(by.get(w,v),v)
print('certified nonzero, smallest absolute values:'); [print('  ',k,nstr(v,4)) for k,v in by.items()]
print('CERTIFIED: a real DIRK tableau with 20 stages, c = A1, satisfies all conditions of order 14 for linear problems')
