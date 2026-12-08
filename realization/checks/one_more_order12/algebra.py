"""Exact identities (sympy, rational functions) used in CHECK.md, Section 2.  Own code; nothing imported from one_more/order12.
Every assert is an identity in the free symbols.   Run: python3 algebra.py"""
import sympy as sp
c,c2,c3,s,c6,c7,c8,c9,ka,v,w,g,x=sp.symbols('c c2 c3 s c6 c7 c8 c9 kappa v w g x')
Z0=lambda e: sp.cancel(sp.together(e))==0
R=sp.Rational
def allzero(l,name):
    l=list(l); assert all(Z0(e) for e in l),name; print("ok (%d identities): %s"%(len(l),name))
# --- (O) the opening with c4=c5=c ------------------------------------------------------------------------------------
# quadrature weights q2,q3,q4 on [0,c] and the four-stage scheme, solved from the conditions (not copied)
q2,q3,q4,a32,a42,a43=sp.symbols('q2 q3 q4 a32 a42 a43')
sol=sp.solve([q2*c2+q3*c3+q4*c-c**2/2,q2*c2**2+q3*c3**2+q4*c**2-c**3/3,q2*c2**3+q3*c3**3+q4*c**3-c**4/4],[q2,q3,q4],dict=True)[0]
Q=[sp.factor(sol[t]) for t in(q2,q3,q4)]
# row u3 A on stages 2,3 must be the functional f -> int_0^c (c-t) f on c, c^2, A c
s3=sp.solve([Q[1]*a32+Q[2]*a42-Q[0]*(c-c2),Q[2]*a43-Q[1]*(c-c3),Q[2]*a43*a32*c2-c**4/24],[a42,a43,a32],dict=True)
assert len(s3)==1; s3={k:sp.factor(t) for k,t in s3[0].items()}
A=sp.zeros(5,5); A[1,0]=s3[a32]; A[2,0]=s3[a42]; A[2,1]=s3[a43]          # stages 2..6; index 0 = stage 2
u3=sp.Matrix([[*Q,0,0]]); u4=sp.Matrix([[0,0,s,1-s,0]])
A[3,:]=((u3-s*A[2,:])/(1-s)).applyfunc(sp.factor)                        # u4 A = u3
assert A[3,2]!=0 and A[3,3]==0
r=c6/c; mu=(1-r)/r; al=6-5*r; be=12*(r-1)                                # rho6(C-c6) = al u4 + be u3/c
nod=[c2,c3,c,c,c6]; rr=[sp.factor((al*u4[j]+be*u3[j]/c)/(nod[j]-c6)) for j in range(4)]
z=sp.factor((mu-sum(rr[j]*nod[j] for j in range(4)))/c6); rho=sp.Matrix([[*rr,z]])
A[4,:]=((u4-u3/c-sp.Matrix([[*rr,0]])*A)/z).applyfunc(sp.factor)         # rho6 A = u4 - u3/c
assert A[4,4]==0
C=sp.diag(*nod); e=sp.Matrix(nod)                                        # e = C eta = A eta on stages 2..6
allzero(list(u4*(C-c*sp.eye(5)))+list(u4*A-u3)+list(rho*A-u4+u3/c)+list(rho*(C-c6*sp.eye(5))-al*u4-be*u3/c),"u4, rho6: recurrences")
print("   rho6 at stages 2,3,6 (factored):",sp.factor(rho[0]),"|",sp.factor(rho[1]),"|",sp.factor(rho[4]))
# u3 on words of length <= 3, u4 and rho6 on words of length 1..4 (w is applied to eta; first letter gives e)
words=lambda n:[[]] if n==0 else [[l]+q for l in 'AC' for q in words(n-1)]
t=sp.symbols('t')
def col(wd):
    y=e; P=t
    for l in reversed(wd[:-1]): y=(A if l=='A' else C)*y; P=sp.integrate(P,t) if l=='A' else sp.expand(t*P)
    return y.applyfunc(sp.factor),P
cols={}
for n in (1,2,3,4):
    for wd in words(n):
        if wd[-1]=='C': cols[''.join(wd)]=col(wd)
def moments(P): return [sp.Poly(P,t).coeff_monomial(t**k) for k in range(1,5)]
Zm=[[c**k for k in range(1,5)],[mu]+[(k-1)*c**(k-1) for k in range(2,5)]]
res=[]
for wd,(y,P) in cols.items():
    m=moments(P)
    if len(wd)<=3: res.append((u3*y)[0]-sp.integrate(P,(t,0,c)))
    for row,Zr in((u4,Zm[0]),(rho,Zm[1])): res.append((row*y)[0]-sum(p*q for p,q in zip(m,Zr)))
allzero(res,"u3 (length<=3), u4, rho6 (length<=4) act on all word columns of the opening as the stated functionals")
# --- functionals on t^1..t^n ---------------------------------------------------------------------------------------------
D=lambda m,y: (lambda f: sp.diff(f,t,m).subs(t,y)); J=lambda f: sp.integrate(sp.expand(f),t)
def F(*terms): return lambda f: sum(co*D(m,y)(sp.expand(f)) for co,m,y in terms)
def left(c,c6,c7,c8,ka,w):
    """coefficients: zeta7 (t-c7) = X7.Z ; zeta8 J - al8 zeta7 = X.Z ; zeta8 (t-c8) - be8 zeta7 = Y.Z   (Z = rows u4, rho6)"""
    mu=(c-c6)/c6; la=c/c8-1; al8=(la-mu)/(ka-mu)
    # be8 from degree 1, y and x from degrees 3,4 as functions of be8 (linear)
    b=sp.symbols('b'); xx,yy=sp.symbols('xx yy')
    E=lambda k:(k*(k+1)*c-c8*k*(k-1)-b*k*c)-xx*c**2-yy*(k-1)*c
    so=sp.solve([E(3),E(4)],[xx,yy],dict=True)[0]
    eq1=2+2*la-c8*w-b*(1+ka)-so[xx]*c-so[yy]*mu
    be8=sp.solve(eq1,b)[0]
    return dict(mu=mu,la=la,al8=sp.factor(al8),be8=sp.factor(be8),X7=((2*c-c7)/c,c-c7),X=((1-al8)/c,1-al8),Y=tuple(sp.factor(so[q].subs(b,be8)) for q in(xx,yy)))
k6=-(c/c6-1)*(c/c7-1)
L=left(c,c6,c7,c8,k6,w)
z7=F((1,1,c),(k6,1,0)); z8=F((1,2,c),(L['la'],2,0),(w,1,0))
Zr=lambda X,k:X[0]*Zm[0][k-1]+X[1]*Zm[1][k-1]
res=[]
for k in range(1,5):
    f=t**k
    res+=[z7(J(f))-c**k, z7((t-c7)*f)-Zr(L['X7'],k), z8(J(f))-L['al8']*z7(f)-Zr(L['X'],k), z8((t-c8)*f)-L['be8']*z7(f)-Zr(L['Y'],k)]
allzero(res,"stages 7 and 8 (degrees 1..4), any c6,c7,c8,w")
print("   alpha8 =",L['al8'],"; beta8 =",L['be8'],"; kappa-mu =",sp.factor(k6-L['mu']))
# stage 9, type I (degrees 1..5; f9(tL')=0 is the equation for v)
sg=-c9/(c-c9); f9=F((1,2,c),(ka,2,0),(v,1,0)); Z7=F((1,1,c),(ka,1,0)); Z8=F((1,2,c),(sg*ka,2,0),(sg*v,1,0))
allzero([e for k in range(1,6) for e in(f9(J(t**k))-Z7(t**k), f9((t-c9)*t**k)-2*Z7(t**k)-(c-c9)*Z8(t**k))],"stage 9: f9 J = z7, f9 (t-c9) = 2 z7 + (c-c9) z8")
# --- stage 9 with c9 = c8 = x (used at the reflected end, node g): f9 (t-x) must be a multiple of z7 ---------------------
th,a,a2,w0,v0,la,k1=sp.symbols('theta a a2 w0 v0 lambda kappa1')
la_=g/x-1
h7=F((1,1,g),(k1,1,0)); h8=F((1,2,g),(la_,2,0),(w0,1,0)); h9=F((1,3,g),(la_,3,0),(w0,2,0),(a,2,g),(a*k1,2,0),(v0,1,0))
allzero([h9(J(t**k))-h8(t**k)-a*h7(t**k) for k in range(1,6)],"reflected stage: f9 J = z8 + a z7 for all a, v")
eq=[sp.expand(h9((t-x)*t**k)-th*h7(t**k)) for k in range(1,6)]
so=sp.solve(eq,[a,w0,v0,th],dict=True)
assert len(so)==1; so={k:sp.factor(q) for k,q in so[0].items()}
allzero([q.subs(so) for q in eq],"reflected stage: f9 (t-x) = theta z7, with a,w,v,theta:")
for k,q in so.items(): print("   ",k,"=",q)
T=sp.symbols('T')                                                        # f9 (t-x) = theta z7 + T z8, T != 0: Jordan block (controls.py)
eT=[sp.expand(h9((t-x)*t**k)-th*h7(t**k)-T*h8(t**k)) for k in range(1,6)]; u=x-g
sT={a:(9*g-6*x-T*g)/(g*u),th:2*(15*g**2-18*g*x+6*x**2-T*g**2)/(g**2*u),
 w0:(T*g**3-3*g**3-2*T*g**2*x+T*g*x**2+9*g*x**2-6*x**3)/(g*x**2*u)+k1*(T*g-9*g+6*x)/(g*u),
 v0:-((T*T-5*T+6)*g**4+(4*T-2*T*T)*g**3*x+(T*T+7*T-6)*g**2*x**2-(6*T+12)*g*x**3+12*x**4)/(g**2*x**3*u)-k1*((T*T-11*T+30)*g**2+(6*T-36)*g*x+12*x**2)/(g**2*x*u)}
allzero([q.subs(sT) for q in eT],"the same with f9 (t-x) = theta z7 + T z8 (formulas used in certify_own.py)")
L6=sum((-1)**k*sp.binomial(6,k)*sp.binomial(6+k,k)*t**k for k in range(7)); Lp=sp.diff(L6,t)
assert L6.subs(t,1)==1 and all(sp.integrate(L6*t**k,(t,0,1))==0 for k in range(6))
kk=sp.solve(h9(sp.expand(t*Lp)).subs(so),k1); assert len(kk)==1
num,den=sp.fraction(sp.factor(kk[0])); print("    kappa' numerator",num,"\n    kappa' denominator",den)
# --- pairing facts ----------------------------------------------------------------------------------------------------------
allzero([sp.integrate(t**j*t*Lp,(t,0,1))-1 for j in range(6)]+[sp.integrate((1-t)*Lp*t**k,(t,0,1)) for k in range(1,6)],"<om tL> = om(1), deg om<=5;  <(1-t)L f> = 0 for f(0)=0, deg f<=5")
print("ALL EXACT IDENTITIES HOLD")
