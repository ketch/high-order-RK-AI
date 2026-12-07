"""Exact tests of Sections 1 and 3 (own code; shares nothing with realization/order12).   Run: python3 sections13.py
Q1 order-10 analogue (14 stages, F_P): (b), (c), (d) and Ann(F_5) = Eh_4 + K l, from the words.
Q2 order-8 analogue (10 stages, index-m data over F_P, functional <(1-t)^m f>/m!): m_stage = 5, VA and V(C-c_5) proportional modulo l, equation (*).
Q3 the polynomial equation (*) itself in characteristic 0, q = 6: uniqueness, exceptional values of th, facts at t = 1.
Q4 the normalization e = e_n with several stages of node 1."""
import sympy as sp, random
from fractions import Fraction
D10='../order10_short/'; D8='../order8/'
class F:                                                     # linear algebra mod P
    def __init__(s,P): s.P=P
    def rref(s,M):
        P=s.P; M=[[x%P for x in r] for r in M]; piv=[]; r=0
        for c in range(len(M[0]) if M else 0):
            i=next((i for i in range(r,len(M)) if M[i][c]),None)
            if i is None: continue
            M[r],M[i]=M[i],M[r]; v=pow(M[r][c],-1,P); M[r]=[x*v%P for x in M[r]]
            for i in range(len(M)):
                if i!=r and M[i][c]: f=M[i][c]; M[i]=[(x-f*y)%P for x,y in zip(M[i],M[r])]
            piv.append(c); r+=1
        return M[:r],piv
    def rank(s,M): return len(s.rref(M)[0]) if M else 0
    def null(s,M,n):
        R,p=s.rref(M) if M else ([],[]); out=[]
        for f in range(n):
            if f in p: continue
            v=[0]*n; v[f]=1
            for r,c in zip(R,p): v[c]=-r[f]%s.P
            out.append(v)
        return out
    def same(s,X,Y): return s.rank(X)==s.rank(Y)==s.rank(X+Y)
def spaces(f,L,R,x0,p0,K,JL,deg):
    """pairs (poly, vector); letters (L, JL) and (R, mult by t)"""
    S=[p0+x0]; out=[]
    for k in range(K+1):
        if k: S=S+[JL(r[:deg])+L(r[deg:]) for r in S]+[[0]+r[:deg-1]+R(r[deg:]) for r in S]
        S,pv=f.rref(S); out.append((S,[r[deg:] for r,c in zip(S,pv) if c>=deg]))
    return out
def polyof(f,S,v,deg):
    n=len(v); X,pv=f.rref([r[deg:]+r[:deg] for r in S]); w=list(v)+[0]*deg; hidden=any(c>=n for c in pv)
    for r,c in zip(X,pv):
        if c<n: w=[(a-w[c]*b)%f.P for a,b in zip(w,r)]
    return (None if any(w[:n]) else [-x%f.P for x in w[n:]]),hidden
def setup(P,A,c,eta,b,K,m=0):
    f=F(P); n=len(c); deg=K+m+3; iv=[0]+[pow(i,-1,P) for i in range(1,deg+1)]
    col=lambda x:[sum(A[i][j]*x[j] for j in range(i))%P for i in range(n)]; row=lambda v:[sum(v[i]*A[i][j] for i in range(j+1,n))%P for j in range(n)]
    C=lambda x:[a*y%P for a,y in zip(c,x)]
    J=lambda p:[0]+[p[i]*iv[i+1]%P for i in range(deg-1)]
    def Js(p): q=J(p); s=sum(q); return [(s-q[0])%P]+[-x%P for x in q[1:]]
    S=spaces(f,col,C,eta,[1]+[0]*(deg-1),K,J,deg)
    w0=[0]*deg; fac=pow(int(sp.factorial(m)),-1,P)
    for i in range(m+1): w0[i]=int(sp.binomial(m,i))*(-1)**i*fac%P
    T=spaces(f,row,C,b,w0,K,Js,deg)
    return f,n,deg,S,T,row,col,Js
vec=lambda r,x,P:sum(a*b for a,b in zip(r,x))%P
def coeffs(e,t,P,deg):
    c=sp.Poly(sp.expand(e),t).all_coeffs()[::-1]; return [int(sp.Rational(x).p)*pow(int(sp.Rational(x).q),-1,P)%P for x in c]+[0]*(deg-len(c))
t=sp.symbols('t')
print('Q1')
for fn,P in (('tableau_F73_PP_exceptional.txt',73),('tableau_F463_PZ.txt',463),('tableau_F1231_PZ.txt',1231)):
    n=14;A=[[0]*n for _ in range(n)];d={'c':[0]*n,'eta':[0]*n,'b':[0]*n}
    for l in open(D10+fn):
        w=l.split()
        if l[0]=='#' or not w: continue
        if w[0]=='a': A[int(w[1])-1][int(w[2])-1]=int(w[3])%P
        else: d[w[0]][int(w[1])-1]=int(w[2])%P
    c,eta,b=d['c'],d['eta'],d['b']; f,n,deg,S,T,row,col,Js=setup(P,A,c,eta,b,5)
    E=lambda X,k:[r[deg:] for r in X[k][0]]
    assert f.same(E(S,5),f.null(T[4][1],n)) and f.same(E(T,5),f.null(S[4][1],n))                     # (b)
    e=[0]*13+[pow(b[-1],-1,P)]; l=[pow(eta[0],-1,P)]+[0]*13; L=sp.diff(sp.legendre(5,2*t-1),t)
    pe,h1=polyof(f,S[5][0],e,deg); pl,h2=polyof(f,T[5][0],l,deg)
    assert not h1 and not h2 and pe==coeffs(t*L,t,P,deg) and pl==coeffs((1-t)*L,t,P,deg)            # (c), q odd: sign +
    pw=[[pow(x,k,P)*y%P for x,y in zip(c,eta)] for k in range(5)]
    assert f.same(E(S,5),S[5][1]+pw+[e]) and all(vec(r,e,P)==0 for r in T[5][1])                    # the decomposition used for (d)
    G=[[vec(r,x,P) for x in S[5][1]] for r in T[5][1]]; assert f.rank(G)==2
    assert f.same(f.null(S[5][1],n),E(T,4)+[l]) and f.rank(E(T,4)+[l])==f.rank(E(T,4))+1            # Ann(F_5) = Eh_4 + K l
    print('  ',fn,'dims F',[len(x[1]) for x in S],'Fh',[len(x[1]) for x in T],': (b),(c),(d), Ann(F_5) = Eh_4 + K l hold')
print('Q2')
for m,P in ((2,79),(3,1613),(4,23)):
    X=[l.split() for l in open(D8+f'datum_m{m}_F{P}.txt') if l[0]!='#']; g=lambda k:[[int(x) for x in l[1:]] for l in X if l[0]==k]
    (c,),(eta,),(b,),A=g('c'),g('eta'),g('b'),g('A'); f,n,deg,S,T,row,col,Js=setup(P,A,c,eta,b,4,m)
    E=lambda X,k:[r[deg:] for r in X[k][0]]; F4=S[4][1]; l=[pow(eta[0],-1,P)]+[0]*9
    assert f.same(f.null(F4,n),E(T,3)+[l]) and f.rank(E(T,3)+[l])==7
    ks=[len(f.null([r[1:r_] for r in F4],r_-1)) for r_ in range(2,8)]; ms=2+next(i for i,k in enumerate(ks) if k); assert ms==5
    V=[0]+f.null([r[1:5] for r in F4],4)[0]+[0]*5
    sol=f.null([list(z) for z in zip(*(E(T,3)+[l,[-x%P for x in V]]))],8); assert len(sol)==1; s=sol[0]; q=pow(s[-1],-1,P); s=[x*q%P for x in s]
    v=[sum(a*r[i] for a,r in zip(s,E(T,3)))%P for i in range(n)]; mu=s[-2]; om,hid=polyof(f,T[3][0],v,deg); assert not hid and any(om)
    assert sum(om)%P==0
    VA=row(V); VC=[x*(y-c[4])%P for x,y in zip(V,c)]; u=VA[1:4]; assert any(u) and f.rank([u,VC[1:4]])==1
    i=next(i for i in range(3) if u[i]); al,be=1,VC[1+i]*pow(u[i],-1,P)%P
    W=Js(om); wl,h3=polyof(f,T[4][0],l,deg); assert wl and not h3
    lhs=[(be*W[k]-al*((om[k-1] if k else 0)-c[4]*om[k]))%P for k in range(deg)]                       # al (t-c) W' + be W, W' = -om
    assert any(lhs) and f.rank([lhs,wl])==1
    print(f'   index {m}, F_{P}: first V at stage {ms}, be/al = {be} (c_4=c_5: {c[3]==c[4]}), (*) holds with nonzero right side')
print('Q3')
c,th,x=sp.symbols('c th x')
for q in (4,6):
    L=sp.diff(sp.expand(sp.legendre(q,2*t-1)),t); rhs=sp.expand((1-t)*L); r=sp.Poly(rhs.subs(t,x+c),x).all_coeffs()[::-1]; N=q
    R=sp.expand(sum(r[k]*(1-c)**k*sp.prod([i+th for i in range(N+1) if i!=k]) for k in range(N+1)))     # (W(1)) * prod (i+th)
    for k in range(N+1): assert sp.expand(R.subs(th,-k)-r[k]*(1-c)**k*sp.prod([i-k for i in range(N+1) if i!=k]))==0
    print(f'   q={q}: cleared relation R(c,th) has factors',[(str(a)[:60],m_) for a,m_ in sp.factor_list(R)[1]])
    W=sum(r[k]*(t-c)**k/(k+th) for k in range(N+1)); assert sp.simplify(sp.expand((t-c)*sp.diff(W,t)+th*W-rhs))==0
    for k in range(N): print(f'     th=-{k}: solvable iff c is a root of',sp.factor(r[k]))
    assert r[N].is_number and r[N]!=0
# order 8: (*) with be = 0 is the cubic of the proof for order 8
L4=sp.diff(sp.expand(sp.legendre(4,2*t-1)),t); assert sp.expand(L4-280*(t-sp.Rational(1,2))*(t**2-t+sp.Rational(1,7)))==0
cp=sp.symbols('cp'); sg=(1-t)*(t-cp); assert sp.expand(sp.diff(sg**2,t)+4*(1-t)*(t-cp)*(t-(1+cp)/2))==0
# the linear relation among <om g>, <om Jg>, <t om g> implied by (*), for random om = -W', g = G', W(1)=W'(1)=0, G(0)=G'(0)=0
random.seed(1); L6=sp.diff(sp.expand(sp.legendre(6,2*t-1)),t)
for k in range(6): assert sp.integrate(sp.expand((1-t)*L6*t**k),(t,0,1))==(-1 if k==0 else 0)
print('   <(1-t)L_6\' g> = -g(0) = 0 for deg g <= 5: each of (*) and its reflection gives one linear relation among the three equations')
print('Q4')
for trial in range(200):
    n=9;P=101;f=F(P); nodes=[0]+[random.choice([1,1,random.randrange(P)]) for _ in range(n-1)]; ones=[i for i in range(n) if nodes[i]==1]
    if len(ones)<3: continue
    A=[[random.randrange(P) if j<i else 0 for j in range(n)] for i in range(n)]; e=[0]*n
    for i in ones: e[i]=random.randrange(P)
    j=next((i for i in range(n) if e[i]),None)
    if j is None: continue
    for i in range(n): A[i][j]=-sum(A[i][k]*e[k] for k in range(j+1,n))*pow(e[j],-1,P)%P                # A e = 0
    if any(A[i][j] for i in range(j+1)): raise AssertionError
    T=[[int(a==b_) for b_ in range(n)] for a in range(n)]
    for i in range(n): T[i][j]=e[i]
    Ti=[r[n:] for r in f.rref([T[i]+[int(i==k) for k in range(n)] for i in range(n)])[0]]
    mul=lambda X,Y:[[sum(a*b_ for a,b_ in zip(r,cc))%P for cc in zip(*Y)] for r in X]
    B=mul(mul(Ti,A),T); Cn=mul(mul(Ti,[[nodes[i]*(i==k) for k in range(n)] for i in range(n)]),T)
    o=[i for i in range(n) if i!=j]+[j]; B=[[B[a][b_] for b_ in o] for a in o]; Cn=[[Cn[a][b_] for b_ in o] for a in o]
    assert all(B[a][b_]==0 for a in range(n) for b_ in range(a,n)) and all(Cn[a][b_]==(nodes[o[a]] if a==b_ else 0) for a in range(n) for b_ in range(n)) and nodes[o[-1]]==1
print('   normalized A strictly lower triangular, C diagonal with last node 1, in all trials')
print('Q5')
for j in range(2,7):                                                                                   # formulas and Gram determinants of CHECK_ORDER12.md, 5.4
    I1=lambda g:sp.integrate(sp.expand(g),(t,t,1)); om=sp.expand(j*(1-t)**(j-1)); z=sp.expand((1-t)*om)
    assert sp.expand(j*I1(om)-z)==0 and sp.expand((1-t)*z-(j+1)*I1(z))==0 and sp.integrate(z,(t,0,1))==sp.Rational(j,j+1)
    for e in (j-1,j): assert sp.Matrix(3,3,lambda a,b_:sp.integrate(sp.expand((1-t)**e*t**(1+a+b_)),(t,0,1))).det()!=0
print('   weights and Gram determinants used in 5.4: correct for j = 2..6')
