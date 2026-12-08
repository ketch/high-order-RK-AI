"""Own certification of an exact 19-stage tableau of order 12 for the caterpillar conditions (CHECK.md, Sections 2 and 3).
Own interval arithmetic (integers times 2^-PREC, outward rounding), own form of the reduced system, own construction.
Nothing is imported from one_more/order12; only the approximate zeros are typed in as starting points.
  python3 certify_own.py            certificate for both zeros, tableau for both, all 4095 conditions enclosed
  python3 certify_own.py controls   negative controls"""
import sys
from fractions import Fraction as Q
from math import factorial
PREC=700; ONE=1<<PREC
class I:
    """interval [a,b]*2^-PREC, a<=b integers"""
    __slots__=("a","b")
    def __init__(s,a,b): assert a<=b; s.a=a; s.b=b
    @staticmethod
    def of(q):
        if isinstance(q,I): return q
        q=Q(q); n=q.numerator<<PREC; d=q.denominator; return I(n//d,-((-n)//d))
    def __add__(s,o): 
        if isinstance(o,Dual): return NotImplemented
        o=I.of(o); return I(s.a+o.a,s.b+o.b)
    __radd__=__add__
    def __neg__(s): return I(-s.b,-s.a)
    def __sub__(s,o):
        if isinstance(o,Dual): return NotImplemented
        o=I.of(o); return I(s.a-o.b,s.b-o.a)
    def __rsub__(s,o): return I.of(o)-s
    def __mul__(s,o):
        if isinstance(o,Dual): return NotImplemented
        o=I.of(o); p=(s.a*o.a,s.a*o.b,s.b*o.a,s.b*o.b); return I(min(p)>>PREC,-((-max(p))>>PREC))
    __rmul__=__mul__
    def inv(s):
        if s.a<=0<=s.b: raise ZeroDivisionError("interval contains 0")
        n=ONE*ONE; return I(n//s.b,-((-n)//s.a))
    def __truediv__(s,o):
        if isinstance(o,Dual): return NotImplemented
        return s*I.of(o).inv()
    def __rtruediv__(s,o): return I.of(o)*s.inv()
    def has0(s): return s.a<=0<=s.b
    def mag(s): return 0 if s.has0() else min(abs(s.a),abs(s.b))
    def mid(s): return Q(s.a+s.b,2*ONE)
    def rad(s): return float(Q(s.b-s.a,2*ONE))
    def __float__(s): return float(s.mid())
class Dual:
    """value and gradient (3 variables) over I"""
    def __init__(s,v,d): s.v=v; s.d=d
    @staticmethod
    def of(o): return o if isinstance(o,Dual) else Dual(I.of(o),[I.of(0)]*3)
    def __add__(s,o): o=Dual.of(o); return Dual(s.v+o.v,[p+q for p,q in zip(s.d,o.d)])
    __radd__=__add__
    def __neg__(s): return Dual(-s.v,[-p for p in s.d])
    def __sub__(s,o): return s+(-Dual.of(o))
    def __rsub__(s,o): return Dual.of(o)-s
    def __mul__(s,o): o=Dual.of(o); return Dual(s.v*o.v,[p*o.v+s.v*q for p,q in zip(s.d,o.d)])
    __rmul__=__mul__
    def inv(s): i=s.v.inv(); return Dual(i,[-(p*i*i) for p in s.d])
    def __truediv__(s,o): return s*Dual.of(o).inv()
    def __rtruediv__(s,o): return Dual.of(o)*s.inv()
    def mag(s): return s.v.mag()
def pw(x,k):
    r=I.of(1)
    for _ in range(k): r=r*x
    return r
def dot(a,b): return sum((p*q for p,q in zip(a[1:],b[1:])),a[0]*b[0])
def solve(M,R):
    """X with M X = R (lists of rows); Gauss-Jordan, pivots certified nonzero"""
    n=len(M); A=[list(M[i])+list(R[i]) for i in range(n)]
    for i in range(n):
        p=max(range(i,n),key=lambda r:A[r][i].mag()); A[i],A[p]=A[p],A[i]; iv=A[i][i].inv(); A[i]=[iv*q for q in A[i]]
        for r in range(n):
            if r!=i: f=A[r][i]; A[r]=[q-f*s for q,s in zip(A[r],A[i])]
    return [A[i][n:] for i in range(n)]
def inverse(M): n=len(M); return solve(M,[[I.of(int(i==j)) for j in range(n)] for i in range(n)])
def det(M):
    if len(M)==1: return M[0][0]
    return sum(((1 if j%2==0 else -1)*M[0][j]*det([r[:j]+r[j+1:] for r in M[1:]]) for j in range(len(M))),I.of(0))
# ---------- data: L = derivative of the shifted Legendre polynomial of degree 6; E = coefficients of tL at t^1..t^6
LEG=[(-1)**k*Q(factorial(6+k),factorial(k)**2*factorial(6-k)) for k in range(7)]
E=[k*LEG[k] for k in range(1,7)]
assert all(sum(LEG[k]*Q(1,k+j+1) for k in range(7))==(0 if j<6 else sum(LEG[k]*Q(1,k+7) for k in range(7))) for j in range(7))
def qsolve(M):
    n=len(M); A=[list(M[i])+[Q(int(i==j)) for j in range(n)] for i in range(n)]
    for i in range(n):
        p=next(r for r in range(i,n) if A[r][i]!=0); A[i],A[p]=A[p],A[i]; d=A[i][i]; A[i]=[q/d for q in A[i]]
        for r in range(n):
            if r!=i and A[r][i]!=0: f=A[r][i]; A[r]=[q-f*s for q,s in zip(A[r],A[i])]
    return [r[n:] for r in A]
GRAM=[[Q(factorial(j)*factorial(k),factorial(j+k+1)) for k in range(1,6)] for j in range(1,6)]    # <(1-t)^j t^k>
GI=qsolve(GRAM)
def ev(m,y,n=5):
    """functional f -> f^(m)(y) on t^1..t^n"""
    return [Q(factorial(k),factorial(k-m))*pw(y,k-m) if k>=m else I.of(0) for k in range(1,n+1)]
def d0(m,n=5): return [Q(factorial(m)) if k==m else Q(0) for k in range(1,n+1)]
def comb(*t): return [sum((co*v[i] for co,v in t[1:]),t[0][0]*t[0][1][i]) for i in range(len(t[0][1]))]
def Jop(P,e=E):
    q=[Q(0)]+[P[k-1]*Q(1,k+1) for k in range(1,6)]; return [q[i]-q[5]*(e[i]/e[5]) for i in range(5)]
def Cop(P,e=E): q=[Q(0)]+list(P); return [q[i]-q[5]*(e[i]/e[5]) for i in range(5)]
TAUJ=Q(0)
def mirrored(g,x,e=E):
    """reflected stages 13,12,11 (functionals z7,z8,f9 in the variable 1-t, node g, c8=c9=x); formulas from algebra.py, kappa' solved from f9(tL)=0"""
    # T = TAUJ is the coefficient of z8 in f9(t-x); it must be 0 (otherwise C has a Jordan block); T != 0 is used by controls.py only
    T=TAUJ; la=g/x-1; u=x-g; g2,g3,x2,x3=g*g,g*g*g,x*x,x*x*x
    a=(9*g-6*x-T*g)/(g*u); theta=2*(15*g2-18*g*x+6*x2-T*g2)/(g2*u)
    w0=(T*g3-3*g3-2*T*g2*x+T*g*x2+9*g*x2-6*x3)/(g*x2*u); w1=(T*g-9*g+6*x)/(g*u)
    v0=-((T*T-5*T+6)*g2*g2+(4*T-2*T*T)*g3*x+(T*T+7*T-6)*g2*x2-(6*T+12)*g*x3+12*x2*x2)/(g2*x3*u)
    v1=-((T*T-11*T+30)*g2+(6*T-36)*g*x+12*x2)/(g2*x*u)
    D=lambda m:ev(m,g,6); d=lambda m:d0(m,6)
    c0=dot(comb((1,D(3)),(la,d(3)),(w0,d(2)),(a,D(2)),(v0,d(1))),e); c1=dot(comb((w1,d(2)),(a,d(2)),(v1,d(1))),e)
    ka=-c0/c1; w=w0+w1*ka; v=v0+v1*ka
    z7=comb((1,D(1)),(ka,d(1))); z8=comb((1,D(2)),(la,d(2)),(w,d(1))); f9=comb((1,D(3)),(la,d(3)),(w,d(2)),(a,D(2)),(a*ka,d(2)),(v,d(1)))
    return dict(z7=z7[:5],z8=z8[:5],f9=f9[:5],ka=ka,la=la,w=w,a=a,theta=theta)
def reduced(c,g,x,e=E):
    """own form: P10 is normalized by P10'(0)=0 (needs P11'(0)!=0), and (e3) is tested with the auxiliary polynomial t+t^2"""
    m=mirrored(g,x,e); P13,P12,P11=[[dot(r,f) for r in GI] for f in (m['z7'],m['z8'],m['f9'])]
    ka=-dot(ev(1,c),P11)/P11[0]; v=-(dot(ev(2,c,6),e)+ka*2*e[1])/e[0]
    f1=dot(ev(2,c),P11); f2=2*ka*P11[1]+v*P11[0]
    # P10'(0)=0 and ka!=0 give P10''(0)=0; then D1 and D2 at c vanish on 5c^2 t^3 - (15/2)c t^4 + 3t^5
    P10=[I.of(0),I.of(0),5*c*c,Q(-15,2)*c,I.of(3)]
    aux=[I.of(1),I.of(1),I.of(0),I.of(0),I.of(0)]
    f3=det([Jop(P10,e),P11,P12,P13,aux])
    return (f1,f2,f3),dict(m=m,P10=P10,P11=P11,P12=P12,P13=P13,ka=ka,v=v,aux=aux)
START=[('0.640690551669172514927374543806','0.183368883260710647530713571585','0.603458137533053619089546058018'),
       ('0.311822254509531448237611378228','0.180693530772810186640147137038','0.561657136151387683298709773137')]
def newton(z,steps=8):
    z=[Q(q) for q in z]
    for _ in range(steps):
        f,_=reduced(*[Dual(I.of(z[i]),[I.of(int(i==j)) for j in range(3)]) for i in range(3)])
        d=solve([q.d for q in f],[[q.v] for q in f]); z=[Q(round((z[i]-d[i][0].mid())*ONE),ONE) for i in range(3)]
    return z
def krawczyk(z,rad,verbose=True):
    box=[I.of(q)+I(-int(rad*ONE),int(rad*ONE)) for q in z]
    fb,_=reduced(*[Dual(box[i],[I.of(int(i==j)) for j in range(3)]) for i in range(3)]); fm,_=reduced(*[I.of(q) for q in z])
    Jb=[q.d for q in fb]; Y=[[I.of(t.mid()) for t in r] for r in inverse([[I.of(t.mid()) for t in r] for r in Jb])]
    K=[]
    for i in range(3):
        s=I.of(z[i])-dot(Y[i],fm)
        for j in range(3): s=s+(int(i==j)-dot(Y[i],[Jb[l][j] for l in range(3)]))*(box[j]-I.of(z[j]))
        K.append(s)
    ok=all(box[i].a<K[i].a and K[i].b<box[i].b for i in range(3))
    if verbose: print("  Krawczyk: box radius %.1e, image radii"%float(rad),["%.1e"%k.rad() for k in K],"inside:",ok)
    return ok,K
def stage78(c,c6,c7,c8,ka,w):
    """formulas of algebra.py (function left)"""
    mu=c/c6-1; la=c/c8-1; al=(la-mu)/(ka-mu)
    # degree 3: 12c-6c8-3bc = x c^2+2yc ; degree 4: 20c-12c8-4bc = x c^2+3yc ; so x = x0+x1 b, y = y0+y1 b
    y0,y1=(8*c-6*c8)/c,-1; x0,x1=(12*c-6*c8-2*c*y0)/(c*c),(-3+2)/c
    # degree 1: 2+2la-c8 w-b(1+ka) = x c + y mu
    b=(2+2*la-c8*w-x0*c-y0*mu)/(1+ka+x1*c+y1*mu)
    return dict(mu=mu,al=al,be=b,X7=((2*c-c7)/c,c-c7),X=((1-al)/c,1-al),Y=(x0+x1*b,y0+y1*b))
def opening(c,c2,c3,s,c6):
    """stages 2..6: A (5x5), rows u4, rho6, Z (2x4), nodes"""
    M=[[c2,c3,c],[c2*c2,c3*c3,c*c],[pw(c2,3),pw(c3,3),pw(c,3)]]
    q=[r[0] for r in solve(M,[[c*c/2],[pw(c,3)/3],[pw(c,4)/4]])]; O=I.of(0)
    a43=q[1]*(c-c3)/q[2]; a32=pw(c,4)/(24*q[2]*a43*c2); a42=(q[0]*(c-c2)-q[1]*a32)/q[2]
    A=[[O]*5 for _ in range(5)]; A[1][0]=a32; A[2][0]=a42; A[2][1]=a43; u3=[*q,O,O]; u4=[O,O,s,1-s,O]
    A[3]=[(u3[j]-s*A[2][j])/(1-s) for j in range(3)]+[O,O]
    al,be,mu=6-5*c6/c,12*(c6/c-1),c/c6-1; nod=[c2,c3,c,c,c6]
    r=[(al*u4[j]+be*u3[j]/c)/(nod[j]-c6) for j in range(4)]; z=(mu-dot(r,nod[:4]))/c6
    A[4]=[(u4[j]-u3[j]/c-sum((r[i]*A[i][j] for i in range(j+1,4)),O))/z for j in range(4)]+[O]
    Z=[[pw(c,k) for k in range(1,5)],[mu]+[(k-1)*pw(c,k-1) for k in range(2,5)]]
    return A,[u4,[*r,z]],Z,nod
def nonzero(q,name,log):
    if q.has0(): raise ZeroDivisionError("not certified nonzero: "+name)
    log.append((abs(float(q)),name))
def build(K,c9,left,right,verbose=True,raw=False):
    """K = enclosure (c,g,x) of the zero; returns A (strictly lower), b, nodes as intervals.  Proved zeros are inserted as exact zeros."""
    O=I.of(0); c,g,x=K; log=[]; f,D=reduced(c,g,x); assert all(q.has0() for q in f)
    P10,P11,P12,P13,ka,v,m=[D[k] for k in('P10','P11','P12','P13','ka','v','m')]
    for q,nm in((c,"c"),(g,"g"),(x,"x"),(x-g,"x-g"),(ka,"kappa"),(v,"v"),(P11[0],"P11'(0)"),(m['theta'],"theta")): nonzero(q,nm,log)
    phi10=lambda y:det([y,P11,P12,P13,D['aux']])                            # kills P11,P12,P13,t+t^2
    f9=comb((1,ev(2,c)),(ka,d0(2)),(v,d0(1)))
    nonzero(f9[0]+f9[1],"f9(t+t^2)",log); nonzero(phi10(P10),"phi10(P10)",log)
    sg=-c9/(c-c9); la=sg*ka; w=sg*v; nonzero(1+la,"1+lambda",log); c8=c/(1+la); c2,c3,s,c6=[I.of(q) if q is not None else c/2 for q in left]; h2,h3,sh,h6=[I.of(q) for q in right]
    mu=c/c6-1; nonzero(mu,"mu",log); nonzero(1-ka/mu,"c/c7",log); c7=c/(1-ka/mu); kh=m['ka']; muh=g/h6-1; nonzero(muh,"mu'",log); nonzero(1-kh/muh,"c'/h7",log); h7=g/(1-kh/muh)
    S=stage78(c,c6,c7,c8,ka,w); Sh=stage78(g,h6,h7,x,kh,m['w'])
    z7=comb((1,ev(1,c)),(ka,d0(1))); z8=comb((1,ev(2,c)),(la,d0(2)),(w,d0(1)))
    I5=[[I.of(int(i==j)) for j in range(5)] for i in range(5)]
    p10=[phi10(r) for r in I5]                                              # as a row
    c10=dot(p10,Cop(P10))/dot(p10,P10); c11=c12=1-x; c13=1-h7
    # phi11 kills P12,P13 and phi12 kills P13 : 5x5 solves with normalizations
    col=lambda rows,rhs:[r[0] for r in solve(rows,[[I.of(q)] for q in rhs])]
    B=[P10,P11,P12,P13]; e3,e1=I5[2],I5[0]
    p11=col([P12,P13,P11,P10,e3],[0,0,1,0,0]); p12=col([P13,P12,P11,P10,e3],[0,1,0,0,0]); p13=col([P13,P12,P11,P10,e3],[1,0,0,0,0])
    nodesQ=[c7,c8,I.of(c9),c10,c11,c12,c13]
    # G has the basis (gamma1,gamma2) dual to rho7=(z7,1,0), rho8=(z8,0,1);  y13=(P13,g13), y12=(P12,g12)
    g13=[-dot(z7,P13),-dot(z8,P13)]; g12=[-dot(z7,P12),-dot(z8,P12)]; dG=g13[0]*g12[1]-g13[1]*g12[0]; nonzero(dG,"det(g13,g12)",log)
    Gi=[[g12[1]/dG,-g12[0]/dG],[-g13[1]/dG,g13[0]/dG]]                       # gamma_k = Gi[0][k] g13 + Gi[1][k] g12
    def rowop(f,op): return [dot(f,op(r)) for r in I5]
    AGT=[[-q for q in rowop(z7,Jop)],[S['al']*p-q for p,q in zip(z7,rowop(z8,Jop))]]
    CGT=[[c7*p-q for p,q in zip(z7,rowop(z7,Cop))],[c8*p+S['be']*r-q for p,r,q in zip(z8,z7,rowop(z8,Cop))]]
    def vecs(op,MGT,d13,d12,lam):
        """images of g13, g12 in T+G from  M y13 = d13 y13,  M y12 = d12 y12 + lam y13"""
        im13=[d13*p-q for p,q in zip(P13,op(P13))]+[d13*g13[k]-dot(MGT[k],P13) for k in(0,1)]
        im12=[d12*p+lam*r-q for p,r,q in zip(P12,P13,op(P12))]+[d12*g12[k]+lam*g13[k]-dot(MGT[k],P12) for k in(0,1)]
        return [[Gi[0][k]*p+Gi[1][k]*q for p,q in zip(im13,im12)] for k in(0,1)]
    AG=vecs(Jop,AGT,O,O,Sh['al']); CG=vecs(Cop,CGT,c13,c12,-Sh['be'])
    AF,U,Z,nF=opening(c,c2,c3,s,c6); AH,Uh,Zh,nH=opening(g,h2,h3,sh,h6)
    n=19; A=[[O]*n for _ in range(n)]; C=[[O]*n for _ in range(n)]; iF=range(1,6); iT=range(6,11); iG=(11,12); iH=range(13,18); e=18
    for i in range(5):
        A[1+i][0]=C[1+i][0]=nF[i]; C[1+i][1+i]=nF[i]; C[17-i][17-i]=1-nH[i]
        for j in range(5): A[1+i][1+j]=AF[i][j]; A[17-i][17-j]=AH[j][i]
    A[6][0]=C[6][0]=I.of(1); C[e][e]=I.of(1)
    for k in range(5):
        u=Jop(I5[k]); q=Cop(I5[k])
        for i in range(5): A[6+i][6+k]=I.of(u[i]); C[6+i][6+k]=I.of(q[i])
        for r in(0,1): A[11+r][6+k]=AGT[r][k]; C[11+r][6+k]=CGT[r][k]
    C[e][10]=I.of(1/E[5]); A[e][10]=I.of(1/E[5]/6)
    for k in(0,1):
        for i in range(7): A[6+i][11+k]=AG[k][i]; C[6+i][11+k]=CG[k][i]
    # F -> G : gamma1 A = u4, gamma1 C = X7.U, gamma2 A = X.U, gamma2 C = Y.U   (minus the functional on T, which is -(...).Z)
    cb=lambda X,V:[X[0]*p+X[1]*q for p,q in zip(*V)]
    for r,(a_,c_) in enumerate((((I.of(1),O),S['X7']),(S['X'],S['Y']))):
        ra,rc=cb(a_,U),cb(c_,U)
        for j in range(5): A[11+r][1+j]=ra[j]; C[11+r][1+j]=rc[j]
    h13=(Uh[0],[-q for q in cb(Sh['X7'],Uh)]); h12=(cb(Sh['X'],Uh),[-q for q in cb(Sh['Y'],Uh)])
    for k in(0,1):
        for j in range(5):
            A[17-j][11+k]=Gi[0][k]*h13[0][j]+Gi[1][k]*h12[0][j]; C[17-j][11+k]=Gi[0][k]*h13[1][j]+Gi[1][k]*h12[1][j]
    b=[O]*n; b[0]=b[e]=I.of(1)
    for k in range(5): b[6+k]=I.of(Q(1,k+2))
    for j in iH: b[j]=I.of(1)
    for k in iG:
        A[e][k]=-dot(b[:18],[A[i][k] for i in range(18)]); C[e][k]=-dot(b[:18],[C[i][k] for i in range(18)])
    for j in iH: A[e][j]=(1-C[j][j])-sum((A[i][j] for i in iH),O)
    # triangular coordinates: rows rho7..rho13 on T+G
    rho=[z7+[I.of(1),O],z8+[O,I.of(1)]]+[f+[O,O] for f in(f9,p10,p11,p12,p13)]
    R=[[I.of(int(i==j)) for j in range(n)] for i in range(n)]
    for i in range(7):
        for j in range(7): R[6+i][6+j]=I.of(rho[i][j])
    ri=inverse([[I.of(q) for q in r] for r in rho]); Ri=[[I.of(int(i==j)) for j in range(n)] for i in range(n)]
    for i in range(7):
        for j in range(7): Ri[6+i][6+j]=ri[i][j]
    mm=lambda X,Y:[[sum((X[i][k]*Y[k][j] for k in range(n) if not(X[i][k].a==0==X[i][k].b)),O) for j in range(n)] for i in range(n)]
    A=mm(mm(R,A),Ri); C=mm(mm(R,C),Ri); b=[dot(b,[Ri[i][j] for i in range(n)]) for j in range(n)]; eta=[I.of(int(i==0)) for i in range(n)]
    nod=[O]+nF+nodesQ+[1-q for q in nH][::-1]+[I.of(1)]
    wid=0
    for i in range(n):
        for j in range(n):
            if j>=i: 
                q=A[i][j]; assert q.has0(),("A not triangular",i+1,j+1,float(q)); A[i][j]=O; wid=max(wid,q.rad())
                q=C[i][j]-(nod[i] if i==j else 0); assert q.has0(),("C not triangular",i+1,j+1,float(q)); C[i][j]=nod[i] if i==j else O; wid=max(wid,q.rad())
    if raw: return A,C,eta,b,nod                                            # triangular, C not yet diagonal (controls.py)
    same={(5,4),(12,11),(16,15)}
    for i,j in same: q=C[i-1][j-1]; assert q.has0(),("Jordan block",i,j,float(q)); C[i-1][j-1]=O; wid=max(wid,q.rad())
    # left eigenvectors s_i of C, unit lower triangular
    S_=[[O]*n for _ in range(n)]; mind=None
    for i in range(n):
        S_[i][i]=I.of(1)
        for j in range(i-1,-1,-1):
            rr=sum((S_[i][k]*C[k][j] for k in range(j+1,i+1)),O)
            if (i+1,j+1) in same: assert j==i-1 and rr.a==0==rr.b; continue
            d=nod[i]-nod[j]; nonzero(d,"c%d-c%d"%(i+1,j+1),log); S_[i][j]=rr/d
    Si=inverse(S_); A=mm(mm(S_,A),Si); eta=[dot(S_[i],eta) for i in range(n)]; b=[dot(b,[Si[i][j] for i in range(n)]) for j in range(n)]
    for i in range(n): nonzero(eta[i],"eta_%d"%(i+1),log)
    for i in range(n):
        for j in range(n):
            if j>=i: assert A[i][j].has0(); A[i][j]=O
            else: A[i][j]=A[i][j]*eta[j]/eta[i]
    b=[p*q for p,q in zip(b,eta)]
    if verbose:
        print("  certified nonzero: %d quantities; smallest:"%len(log),["%s %.2e"%(k,q) for q,k in sorted(log)[:5]]); print("  widest interval around a proved zero: %.1e"%wid)
        print("  nodes",["%.6f"%float(q) for q in nod]); print("  max |a_ij| %.5g, max |b_i| %.5g, widest entry of A %.1e"%(max(abs(float(q)) for r in A for q in r),max(abs(float(q)) for q in b),max(q.rad() for r in A for q in r)))
    return A,b,nod
def conditions(A,b,nod,L=12):
    """encloses b w(A,C)1 - <w(J,t)1> for all words of length <= L; per length: words, intervals without 0, largest upper bound of |residual|"""
    n=len(b); out=[[0,0,0.] for _ in range(L+1)]
    rs=[sum(A[i],I.of(0))-nod[i] for i in range(n)]; assert all(q.has0() for q in rs)
    st=[([I.of(1)]*n,{0:Q(1)},0)]
    while st:
        y,P,l=st.pop(); q=dot(b,y)-sum(v/(k+1) for k,v in P.items()); o=out[l]; o[0]+=1; o[1]+=not q.has0(); o[2]=max(o[2],float(Q(max(abs(q.a),abs(q.b)),ONE)))
        if l<L:
            st.append(([sum((A[i][j]*y[j] for j in range(i)),I.of(0)) for i in range(n)],{k+1:v/(k+1) for k,v in P.items()},l+1))
            st.append(([p*q for p,q in zip(nod,y)],{k+1:v for k,v in P.items()},l+1))
    return out
PAR=[(Q(4,5),(Q(1,4),None,Q(1,3),Q(2,5)),(Q(1,15),Q(1,9),Q(2,5),Q(1,4))),
     (Q(1,2),(Q(1,7),Q(1,5),Q(1,3),Q(2,9)),(Q(1,15),Q(1,9),Q(2,5),Q(1,4)))]
def save(A,b,fn):
    from mpmath import mp,mpf
    mp.dps=100
    with open(fn,"w") as f:
        f.write("# midpoints of certified intervals, certify_own.py; linear problems only\n"); s=lambda q:mp.nstr(mpf(q.mid().numerator)/q.mid().denominator,80)
        for i in range(19):
            for j in range(i): f.write("a %d %d %s\n"%(i+1,j+1,s(A[i][j])))
        for i in range(19): f.write("b %d %s\n"%(i+1,s(b[i])))
if __name__=="__main__" and sys.argv[1:]==[]:
    for k in(0,1):
        print("zero",k); z=newton(START[k]); ok,K=krawczyk(z,Q(1,10**60)); assert ok
        print("  (c,g,x) =",[ "%.20f"%float(q) for q in K]); A,b,nod=build(K,*PAR[k])
        r=conditions(A,b,nod,12 if k==0 else 11)
        print("  words of length <= 11: %d, intervals without 0: %d, largest bound of |residual|: %.1e"%(sum(o[0] for o in r[:12]),sum(o[1] for o in r[:12]),max(o[2] for o in r[:12])))
        assert sum(o[0] for o in r[:12])==4095 and not any(o[1] for o in r[:12])
        if k==0: print("  words of length 12: %d, certified violated: %d, largest residual %.2e"%tuple(r[12]))
        import os
        fn=os.path.join(os.path.dirname(os.path.abspath(__file__)),"own_zero%d.txt"%k); save(A,b,fn)
