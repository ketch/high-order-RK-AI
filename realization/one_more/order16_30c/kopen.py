"""kopen.py: class II, left (9,11) end of type A from the six isolated openings of
../../moderate/explicit20to22/NOTES.md, Section 3 (I beta F4, II alpha F4; orders 7, 8, 8, 8 at stages 12-15).
The rows of order 8 kill K iff K(g*t) lies in U(8) = <u, t u, J u, b, t b> (unit c_4 = c_5 = 1, g = true c_4).
Three functionals vanish on U(8); their values on K(g t) are polynomials in g. Exact over Q(x), x a root of the quintic.
Prints the resultants (reduced modulo the quintic): if one is nonzero, no scale g works for any root x [X]."""
import sympy as sp, sys
s,g,x,k=sp.symbols('s g x k'); Q=sp.Rational
J=lambda f: sp.integrate(sp.expand(f),(s,0,s))
p3=sp.expand(s*(s-1)*(s-Q(1,2)))
def F4(h,e):
    h=sp.Poly(sp.expand(h),s); return s+sum(e*h.coeff_monomial(s**j)/(j-1)*s**j for j in range(2,6))
co=lambda f,lo,hi: [sp.expand(f).coeff(s,j) for j in range(lo,hi+1)]
# K: polynomial of V_8 = s P_7 with int_0^1 (1-t) t^a K = 0 for a = 0..6 (B(V_7,K) = 0)
kk=sp.symbols('k1:9'); Kp=sum(kk[j-1]*s**j for j in range(1,9))
sol=sp.solve([sp.integrate((1-s)*s**a*Kp,(s,0,1)) for a in range(7)],kk[:-1],dict=True)[0]
Kp=sp.expand(Kp.subs(sol).subs(kk[-1],1)); Kp=sp.expand(Kp*sp.ilcm(*[sp.fraction(c)[1] for c in co(Kp,1,8)]))
print('K =',sp.factor(Kp))
assert all(sp.integrate((1-s)*s**a*Kp,(s,0,1))==0 for a in range(7))
def run(name,v0,var,m,ctl=None):
    m=sp.Poly(m,var); print('==',name,' minimal polynomial',m.as_expr(),' irreducible:',m.is_irreducible,flush=True)
    def red(e):                                   # element of Q(var) -> Q[var]/(m) (denominators inverted modulo m)
        nu,de=sp.fraction(sp.together(sp.sympify(e))); nu=sp.Poly(nu,var); de=sp.Poly(de,var)
        assert sp.rem(de,m).as_expr()!=0; return sp.rem(nu*sp.Poly(sp.invert(de.as_expr(),m.as_expr(),var),var),m).as_expr()
    def nullspace(rows):                          # Gauss over the field Q[var]/(m); rows: lists of elements
        A=[[red(c) for c in r] for r in rows]; nr,nc=len(A),len(A[0]); piv=[]; r=0
        for c in range(nc):
            p=next((i for i in range(r,nr) if A[i][c]!=0),None)
            if p is None: continue
            A[r],A[p]=A[p],A[r]; iv=red(1/sp.sympify(A[r][c]) if False else sp.invert(A[r][c],m.as_expr(),var))
            A[r]=[red(sp.expand(z*iv)) for z in A[r]]
            for i in range(nr):
                if i!=r and A[i][c]!=0: f=A[i][c]; A[i]=[red(sp.expand(A[i][jj]-f*A[r][jj])) for jj in range(nc)]
            piv.append(c); r+=1
            if r==nr: break
        free=[c for c in range(nc) if c not in piv]; N=[]
        for f in free:
            v=[0]*nc; v[f]=1
            for i,c in enumerate(piv): v[c]=red(-A[i][f])
            N.append(v)
        return N
    om=J(v0); u=J(om); a=sp.expand(s*v0-2*om)
    M=[co(f,3,8) for f in [s**2*a,s*a,a,u,s*u,J(u)]]                  # (*): g a in <u, s u, J u>
    n=nullspace([list(c) for c in zip(*M)]); assert len(n)==1, len(n)
    n=n[0]; assert n[0]!=0, 'leading coefficient of g is 0'
    gq=sp.expand(n[0]*s**2+n[1]*s+n[2]); b=sp.expand(gq*v0)
    S=[co(f,1,8) for f in [u,s*u,J(u),b,s*b]]
    if ctl is not None: S[4]=co(Kp.subs(s,ctl*s),1,8); print('   CONTROL: t b replaced by K(%s t); the resultants must vanish'%ctl)
    print('   g = s^2 - P s + M at the real roots: ',[(sp.N(-(n[1]/n[0]).subs(var,z),8),sp.N((n[2]/n[0]).subs(var,z),8)) for z in sp.Poly(m,var).real_roots()])
    L=nullspace([list(c) for c in zip(*S)]) if False else None
    # annihilator of U(8): vectors l with sum_j l_j f_j = 0 for f in U(8): nullspace of the 5 x 8 matrix
    L=nullspace(S); print('   dim U(8) = %d, annihilator dim %d'%(8-len(L),len(L)),flush=True)
    Kg=co(Kp.subs(s,g*s),1,8)
    P=[sp.Poly(sp.expand(sum(l[j]*Kg[j] for j in range(8))),g) for l in L]
    def strip(p):                                                      # g = 0 is excluded: remove every factor g
        while p.degree()>0 and p.eval(0)==0: p=sp.Poly(sp.cancel(p.as_expr()/g),g)
        return p
    P=[strip(p) for p in P]
    for i in range(len(P)):
        for j in range(i+1,len(P)):
            R=sp.resultant(P[i].as_expr(),P[j].as_expr(),g)
            print('   functionals %d,%d: degrees in g %d,%d; resultant mod m: %s; leading coefficients mod m zero: %s %s'%(i,j,P[i].degree(),P[j].degree(),'zero' if red(R)==0 else 'nonzero',red(P[i].LC())==0,red(P[j].LC())==0),flush=True)
q=J(p3)*4
if len(sys.argv)>1 and sys.argv[1]=='control': run('I beta F4',F4((s-x)*q,(24*x**2-24*x-12)/(8*x**3-11*x**2)),x,64*x**5-276*x**4+384*x**3-89*x**2-160*x+62,ctl=sp.Rational(3,2)); sys.exit()
run('I beta F4',F4((s-x)*q,(24*x**2-24*x-12)/(8*x**3-11*x**2)),x,64*x**5-276*x**4+384*x**3-89*x**2-160*x+62)
ga=sp.symbols('ga')
eIa=6*(2*ga-1)*(3*ga**2-3*ga-2)/(ga**2*(12*ga**2-25*ga+11))      # I alpha F2 (../order14_proof3/f2curves.py; Q2det factor of degree (1,4))
vIa=s+sum(c*s**(j+2) for j,c in enumerate([-eIa*ga,eIa*ga+Q(2,3)*eIa,-eIa*ga/3-Q(5,6)*eIa,Q(3,10)*eIa]))
if len(sys.argv)>1 and sys.argv[1]=='F2':                       # factors of Delta on this curve (openA.delta); 2g-1, 3g^2-3g-2 give e = 0
    sys.path.insert(0,'../../moderate/explicit20to22'); import openA
    print([(sp.Poly(f,ga).degree(),mm,f) for f,mm in sp.factor_list(sp.numer(sp.together(openA.delta(vIa.subs(s,openA.s),ga))))[1]]); sys.exit()
run('I alpha F2, cubic',vIa,ga,18*ga**3-51*ga**2+49*ga-20)
run('I alpha F2, quintic',vIa,ga,432*ga**5-2250*ga**4+3993*ga**3-1830*ga**2-1609*ga+1184)
ee=sp.symbols('ee')
run('I beta F4h (x = 1/2; Delta = 0 only at e = 12, where p = w)',F4((s-Q(1,2))*q,ee),ee,ee-12)
run('II alpha F4',F4(J((s-k)*p3),(72*k**3-108*k**2+12*k+12)/(6*k**4-10*k**3+3*k**2)),k,216*k**5-738*k**4+723*k**3+72*k**2-346*k+48)
