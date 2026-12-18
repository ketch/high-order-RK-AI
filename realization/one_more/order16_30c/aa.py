"""aa.py FAM1 FAM2 PRIME OUT: msolve input for class I pairs of type A ends (W = <J om, (t-x) om>, om = J(v0(gam t)),
planes.cpp convention) over families of v0 with rational parametrizations.  Equations: the twelve join numbers
B(w', h), w' in W', h in {w, Jw, tw : w in W} (O30, Section 3; checked at the pair found modulo 61 by aa61.py), and
z*gam*gam'*den*den' - 1 (scales nonzero, parameters away from poles and from e = 0, where v0 = t and W degenerates).  Coefficients reduced modulo PRIME.
Families (v0 up to a factor; ../../moderate/explicit20to22/openA.py, ../order14_proof3/f2curves.py):
  IaF4 (e), IbF4 (x = c_8), IIaF4 (k = c_6), IaF2 (g), IbF4h (e; x = 1/2)."""
import sympy as sp, sys
t=sp.symbols('t'); Q=sp.Rational
J=lambda f: sp.integrate(sp.expand(f),(t,0,t))
p3=sp.expand(t*(t-1)*(t-Q(1,2))); q4=sp.expand(4*J(p3))
def F4(h,e):
    h=sp.Poly(sp.expand(h),t); return t+sum(e*h.coeff_monomial(t**j)/(j-1)*t**j for j in range(2,6))
def fam(nm,P):
    if nm=='IaF4': return F4(J(p3),P),[P]
    if nm=='IbF4': return F4((t-P)*q4,(24*P**2-24*P-12)/(8*P**3-11*P**2)),[P,8*P-11,2*P**2-2*P-1]
    if nm=='IIaF4': return F4(J((t-P)*p3),(72*P**3-108*P**2+12*P+12)/(6*P**4-10*P**3+3*P**2)),[P,6*P**2-10*P+3,6*P**3-9*P**2+P+1]
    if nm=='IaF2':
        e=6*(2*P-1)*(3*P**2-3*P-2)/(P**2*(12*P**2-25*P+11)); return t+sum(c*t**(j+2) for j,c in enumerate([-e*P,e*P+Q(2,3)*e,-e*P/3-Q(5,6)*e,Q(3,10)*e])),[P,12*P**2-25*P+11,2*P-1,3*P**2-3*P-2]
    if nm=='IbF4h': return F4((t-Q(1,2))*q4,P),[P]
def plane(nm,P,gam,x):
    v0,nz=fam(nm,P); v0=sp.together(v0); num,den=sp.fraction(v0); v0=sp.expand(num)    # clear denominators (a factor of v0)
    nz=nz+[f for f,m in sp.factor_list(den)[1] if f.free_symbols]
    v=sp.expand(v0.subs(t,gam*t)); om=J(v); return [J(om),sp.expand((t-x)*om)],nz
def B(f,g):
    F=sp.Poly(f,t); G=sp.Poly(g,t); r=0
    for (i,),a in F.terms():
        for (j,),b in G.terms(): r+=a*b*sp.factorial(i)*sp.factorial(j)/sp.factorial(i+j+1)
    return sp.expand(r)
def system(f1,f2):
    P1,g1,x1,P2,g2,x2,z=sp.symbols('p1 g1 x1 p2 g2 x2 z')
    W,n1=plane(f1,P1,g1,x1); Wp,n2=plane(f2,P2,g2,x2)
    eqs=[B(wp,h) for wp in Wp for w in W for h in (w,J(w),sp.expand(t*w))]
    sat=z*g1*g2*sp.prod(n1)*sp.prod(n2)-1
    return [P1,g1,x1,P2,g2,x2,z],eqs,sat
def write(f1,f2,p,out):
    V,E,sat=system(f1,f2); polys=[sp.Poly(e,*V) for e in E+[sp.expand(sat)]]
    lines=[]
    for P in polys:
        terms=[]
        for mon,c in P.terms():
            c=sp.Rational(c); cm=int(c.p)*pow(int(c.q),p-2,p)%p
            if cm==0: continue
            terms.append(str(cm)+''.join('*%s^%d'%(str(v),d) if d>1 else ('*%s'%str(v) if d==1 else '') for v,d in zip(V,mon)))
        if terms: lines.append('+'.join(terms))
    s=','.join(str(v) for v in V)+'\n%d\n'%p+',\n'.join(lines)+'\n'
    assert '(' not in s and ')' not in s
    open(out,'w').write(s); print(out,'equations',len(lines),'max total degree',max(P.total_degree() for P in polys))
if __name__=='__main__':
    write(sys.argv[1],sys.argv[2],int(sys.argv[3]),sys.argv[4])
