"""Tests of the steps of PROOF.md on data, from the definitions, exact over finite fields.   Run: python3 test_structure.py   (a few seconds)
No tableau of order 13 with 20 stages exists, so the same steps are tested where objects are available:
(a) order 9, 12 stages, field with 139^2 elements (../checks/order9): v in Eh_3 on stages 1..7, y in E_4 + K e on stages 8..11 with polynomial H = theta T, T in P_2.
    Step 3 becomes <sigma theta T r> = 0 for all r in P_2, although T != 0.
(b) order 10, 14 stages (../checks/order10_short/tableau_F*.txt): v in Eh_3 on stages 1..9, y in E_4 + K e on stages 8..13; only the word A^2 is available: <sigma^2 J(theta T)> = 0.
(c) openings with eight stages of the type left by Proposition 3 of ../order12/PROOF_H0.md (built by ../order12/h0_openings.py): the combinations of words of length <= 4
    that vanish on stages 1..8 have the polynomials const*(theta^3)''."""
import glob,os,io,contextlib,importlib.util
here=os.path.dirname(os.path.abspath(__file__))
class F:                                                             # x + y r, r^2 = -5 (a field if -5 is not a square; with y = 0 simply F_P)
    P=139
    def __init__(s,x,y=0): s.x=x%F.P; s.y=y%F.P
    def __add__(s,o): o=o if isinstance(o,F) else F(o); return F(s.x+o.x,s.y+o.y)
    __radd__=__add__
    def __neg__(s): return F(-s.x,-s.y)
    def __sub__(s,o): return s+(-o if isinstance(o,F) else F(-o))
    def __rsub__(s,o): return F(o)-s
    def __mul__(s,o): o=o if isinstance(o,F) else F(o); return F(s.x*o.x-5*s.y*o.y,s.x*o.y+s.y*o.x)
    __rmul__=__mul__
    def inv(s): n=pow(s.x*s.x+5*s.y*s.y,-1,F.P); return F(s.x*n,-s.y*n)
    def __bool__(s): return bool(s.x or s.y)
    def __eq__(s,o): return not (s-o)
def rref(M):
    M=[r[:] for r in M]; pv=[]; r=0
    for c in range(len(M[0]) if M else 0):
        i=next((i for i in range(r,len(M)) if M[i][c]),None)
        if i is None: continue
        M[r],M[i]=M[i],M[r]; iv=M[r][c].inv(); M[r]=[z*iv for z in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][c]: f=M[i][c]; M[i]=[a-f*b for a,b in zip(M[i],M[r])]
        pv.append(c); r+=1
    return M[:r],pv
rank=lambda M:len(rref(M)[0])
def vanishing(vecs,zero):                                            # subspace of span(vecs) whose coordinates in `zero` vanish
    m=len(vecs[0]); order=list(zero)+[i for i in range(m) if i not in zero]
    R,pv=rref([[w[i] for i in order] for w in vecs]); out=[]
    for r,p in zip(R,pv):
        if p>=len(zero): w=[None]*m; [w.__setitem__(i,z) for i,z in zip(order,r)]; out.append(w)
    return out
dot=lambda a,b:sum((x*y for x,y in zip(a,b)),F(0))
mv=lambda A,x:[dot(r,x) for r in A]
pm=lambda f,g:[sum((f[i]*g[k-i] for i in range(len(f)) if 0<=k-i<len(g)),F(0)) for k in range(len(f)+len(g)-1)]
J=lambda f:[F(0)]+[c*F(k+1).inv() for k,c in enumerate(f)]
d=lambda f:[c*k for k,c in enumerate(f)][1:]
integral=lambda f:sum((c*F(k+1).inv() for k,c in enumerate(f)),F(0))
ev=lambda f,x:sum((c*pw(x,k) for k,c in enumerate(f)),F(0))
def pw(x,k): return F(1) if k==0 else x*pw(x,k-1)
def divide(f,r):                                                     # f/(t-r), asserts exactness
    f=f[:]; out=[F(0)]*(len(f)-1)
    for k in range(len(f)-1,0,-1): out[k-1]=f[k]; f[k-1]=f[k-1]+r*f[k]
    assert not f[0]; return out
def words(A,C,start,K,deg1=0):                                       # (column, degree, coefficient): column w eta with polynomial coefficient*t^degree
    lev=[(start,deg1,F(1))]; out=lev[:]
    for k in range(deg1+1,K+1):
        lev=[z for x,g,c in lev for z in ((mv(A,x),k,c*F(k).inv()),(mv(C,x),k,c))]; out+=lev
    return out
ext=lambda W,K,extra=0:[x+[c if j==g else F(0) for j in range(K+1)]+[F(0)]*extra for x,g,c in W]
def run(A,c,eta,b,p,name):
    n=len(c); one=F(1); C=[[c[i] if i==j else F(0) for j in range(n)] for i in range(n)]
    assert all(dot(b,x)==k*F(g+1).inv() for x,g,k in words(A,C,eta,p-1))                                     # order conditions
    AT=[[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)]; CT=[[one-c[n-1-i] if i==j else F(0) for j in range(n)] for i in range(n)]
    bT=b[::-1]; assert all(u==w for u,w in zip(mv(AT,bT),mv(CT,bT)))                                         # h = 0
    cc,c1=c[3],c[n-4]; assert c[4]==cc and c[n-5]==c1 and cc and c1!=one
    th=[F(0),-cc,one]; sg=[-c1,one+c1,-one]                                                                  # theta=t(t-c), sigma=(1-t)(t-c')
    # v in Eh_3 on stages 1..n-5 (reflected: zero on the first five), weight as polynomial in 1-t
    V=vanishing(ext(words(AT,CT,bT,3),3),range(5)); assert len(V)==1; v=V[0][:n][::-1]; om1=V[0][n:]
    om=[F(0)]
    for k,a in enumerate(om1):
        g=[one]
        for _ in range(k): g=pm(g,[one,-one])
        om=[(om[i] if i<len(om) else F(0))+(a*g[i] if i<len(g) else F(0)) for i in range(max(len(om),len(g)))]
    s2=d(pm(sg,sg)); i0=next(i for i,z in enumerate(s2) if z); f=om[i0]*s2[i0].inv(); assert f and all(a==f*b_ for a,b_ in zip(om,s2)); om=s2; v=[z*f.inv() for z in v]
    # y in E_4 + K e on stages 8..n-1
    E4=ext(words(A,C,eta,4),4,1); e=[F(0)]*(n-1)+[one]; assert rank([r[:n] for r in E4])==8 and rank([r[:n] for r in E4]+[e])==9
    Y=vanishing(E4+[e+[F(0)]*5+[one]],list(range(7))+[n-1]); res=[]
    assert Y
    for w in Y:
        y,H=w[:n],w[n:n+5]; assert any(H) and not H[0] and not ev(H,cc)
        T=divide(H[1:],cc); assert all(a==b_ for a,b_ in zip(pm(th,T),H))
        assert not dot(v,mv(A,mv(A,y)))                                    # supports only
        if n==12:
            assert not any(v[7:])
            for wy,wH in ((y,H),(mv(A,y),J(H)),(mv(C,y),[F(0)]+H)): assert not dot(v,wy) and not integral(pm(om,wH))
            w0=pm(pm(sg,th),T); assert not any(integral([F(0)]*i+w0) for i in range(3)); res.append('<sigma theta T t^i>=0, i=0,1,2')
        else:                                                              # lengths 3+2+4 = 9 = p-1 (at order 9 this word is too long)
            assert p==10 and not integral(pm(om,J(J(H)))) and not integral(pm(pm(sg,sg),J(H))); res.append('<sigma^2 J(theta T)>=0')
    print(name,'dim of the space of y:',len(Y),'; H=theta*T != 0;',res[0])
# (a)
X=[l.split() for l in open(here+'/../checks/order9/tableau_F139sq.txt') if l[0]!='#' and l.split()]; F.P=139
assert pow(-5,(139-1)//2,139)==138
n=12; A=[[F(0)]*n for _ in range(n)]; b=[F(0)]*n
for l in X:
    if l[0]=='a': A[int(l[1])-1][int(l[2])-1]=F(int(l[3]),int(l[4]))
    else: assert l[0]=='b'; b[int(l[1])-1]=F(int(l[2]),int(l[3]))
run(A,[sum(r,F(0)) for r in A],[F(1)]*n,b,9,'(a) order 9, F_139^2:')
# (b)
fs=sorted(glob.glob(here+'/../checks/order10_short/tableau_F*.txt')); assert len(fs)==4
for fn in fs:
    F.P=int(os.path.basename(fn).split('_')[1][1:]); n=14; A=[[F(0)]*n for _ in range(n)]; V={k:[F(0)]*n for k in ('c','eta','b')}
    for l in open(fn):
        l=l.split()
        if not l or l[0][0]=='#': continue
        if l[0]=='a': A[int(l[1])-1][int(l[2])-1]=F(int(l[3]))
        else: V[l[0]][int(l[1])-1]=F(int(l[2]))
    run(A,V['c'],V['eta'],V['b'],10,f'(b) order 10, F_{F.P}:')
# (c)
sp=importlib.util.spec_from_file_location('h0_openings',here+'/../order12/h0_openings.py'); m=importlib.util.module_from_spec(sp)
with contextlib.redirect_stdout(io.StringIO()): sp.loader.exec_module(m)
got=[]
def grab(MA,MC,m1,ranks,name): got.append((MA,MC,m1))
m.test=grab; [m.typeB() for _ in range(3)]; F.P=m.P; assert len(got)==3
for MA,MC,m1 in got:                                                 # stages 2..8 in a triangular basis, node x = 1; vanishing on all of them does not depend on the basis
    A,C=([[F(z) for z in r] for r in M] for M in (MA,MC)); W=words(A,C,[F(z) for z in m1],4,1)
    Z=vanishing(ext(W,4),range(7)); Z=[w[7:] for w in Z if any(w[7:])]; assert rank(Z)==1
    th=[F(0),F(-1),F(1)]; g=d(d(pm(th,pm(th,th)))); assert rank(Z+[g])==1 and not Z[0][0]
    print('(c) opening: polynomials in degree <= 4 of combinations vanishing on stages 1..8: const*(theta^3)\'\'')
print('all assertions hold')
