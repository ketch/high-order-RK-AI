"""cls2.py STATE VARIANT MODE PRIME OUT: msolve input for class II, type A ends with stages of orders 7, 8, 8, 8 at 12-15
(explicit20to22, Sections 2-3) whose rows of order 8 kill K (Section 4b), over the state STATE (Ia, Ib, IIa, IIb; moments
of planes.cpp, parameters a, b) and VARIANT F4 (v0 = v_t, v = lam v_t) or F2 (v0 = v_J, J^2 f in Q_2(v0), f = v_t).
All with auxiliary unknowns, no parametrization:
  v0 = t + v2 t^2 + .. + v5 t^5 in V (normalized v_1 = 1; v0 in t^2 P is not covered), relation t v_t + J v_J + v = 0 in V;
  Delta: g0 s^2 a + g1 s a + g2 a + m0 u + m1 s u + m2 J u = 0, a = t v0 - 2 J v0, u = J^2 v0, g0 = 1;
  K: K(gam t) = r1 u + r2 t u + r3 J u + r4 b + r5 t b, b = g v0;  z * gam * (state conditions) = 1.
MODE = K (all) or noK (without the K block: control, solutions must exist where explicit20to22 found openings)."""
import sympy as sp, sys
t=sp.symbols('t'); Q=sp.Rational
J=lambda f: sp.integrate(sp.expand(f),(t,0,t))
co=lambda f,lo,hi: [sp.expand(f).coeff(t,j) for j in range(lo,hi+1)]
a,b=sp.symbols('a b')
def moments(st):
    if st=='Ia': return [b,a,6,12,20,30],[]
    if st=='Ib':
        F=[1+b,2,3,4,5,6]; n=[0]
        for j in range(5): n.append(sp.expand(a*n[-1]+F[j]))
        e=[a**(j+1) for j in range(6)]; g=J(J(t**2-2*t**3+t**4)); gc=co(g,1,6)
        p=sum(x*y for x,y in zip(e,gc)); r=-sum(x*y for x,y in zip(n,gc)); return [sp.expand(r*e[j]+p*n[j]) for j in range(6)],[a]
    if st=='IIa':
        l=lambda x: 6*x**4-15*x**3+10*x**2; p,r=l(1),-l(a); return [b]+[sp.expand(j*(p*a**(j-2)+r)) for j in range(2,7)],[a,a-1]
    k,s=a,b; sg=4*s**3-9*s**2+5*s+k*(-6*s**2+15*s-10); bb=s*(4*k-5)-(6*k-5)*(k-1)
    A1=k**3*(k-1)*bb; A2=sg*s**3
    return [sp.expand(A1*s**j+A2*((1-s)*k**(j-1)-k*k*(6*k*k-15*k+10)*(k-s))) for j in range(1,7)],[k,k-1,s]
Kp=t*(2*t-1)*(715*t**6-2145*t**5+2431*t**4-1287*t**3+319*t**2-33*t+1)
def system(st,var,mode):
    m,nz=moments(st)
    Ev=lambda f: [sum(m[j+i]*c for j,c in enumerate(co(f,1,5))) for i in (0,1)]+[sum(m[j+1]*c/(j+2) for j,c in enumerate(co(f,1,5)))]   # N(f), N(t f), N(J f)
    vs=sp.symbols('v2:6'); v0=t+sum(c*t**(j+2) for j,c in enumerate(vs)); eqs=Ev(v0); V=[a,b]+list(vs)
    if var=='F4':
        w=sp.symbols('w1:6'); lam=sp.symbols('lam'); vJ=sum(c*t**(j+1) for j,c in enumerate(w)); V+=list(w)+[lam]
        eqs+=Ev(vJ)+co(t*v0+J(vJ)+lam*v0,1,6)
    else:
        f=sp.symbols('f1:6'); kap=sp.symbols('k1:7'); fp=sum(c*t**(j+1) for j,c in enumerate(f)); V+=list(f)+list(kap)
        vv=-(t*fp+J(v0)); eqs+=Ev(fp)+[sp.expand(vv).coeff(t,6)]+Ev(sum(sp.expand(vv).coeff(t,j)*t**j for j in range(1,6)))
        Q2=[v0,t*v0,t*t*v0,J(v0),t*J(v0),J(J(v0))]; eqs+=co(J(J(fp))-sum(k*q for k,q in zip(kap,Q2)),1,7)
    om=J(v0); u=J(om); aa=sp.expand(t*v0-2*om)
    g1,g2,m0,m1,m2=sp.symbols('g1 g2 m0 m1 m2'); V+=[g1,g2,m0,m1,m2]
    eqs+=co(t*t*aa+g1*t*aa+g2*aa+m0*u+m1*t*u+m2*J(u),1,9)
    gam,z=sp.symbols('gam z'); sat=[]
    if mode=='K':
        r=sp.symbols('r1:6'); V+=list(r)+[gam]; bq=sp.expand((t*t+g1*t+g2)*v0)
        eqs+=co(Kp.subs(t,gam*t)-(r[0]*u+r[1]*t*u+r[2]*J(u)+r[3]*bq+r[4]*t*bq),1,9); sat=[gam]
    V+=[z]; eqs.append(z*sp.prod(sat+nz)-1)
    eqs=[sp.expand(e) for e in eqs]; return V,[e for e in eqs if e!=0]
def write(st,var,mode,p,out):
    V,E=system(st,var,mode); lines=[]
    for e in E:
        P=sp.Poly(e,*V); terms=[]
        for mon,c in P.terms():
            c=sp.Rational(c); cm=int(c.p)*pow(int(c.q),p-2,p)%p
            if cm: terms.append(str(cm)+''.join('*%s^%d'%(str(x),d) if d>1 else ('*%s'%str(x) if d==1 else '') for x,d in zip(V,mon)))
        if terms: lines.append('+'.join(terms))
    txt=','.join(map(str,V))+'\n%d\n'%p+',\n'.join(lines)+'\n'; assert '(' not in txt
    open(out,'w').write(txt); print(out,len(V),'unknowns',len(lines),'equations')
if __name__=='__main__': write(sys.argv[1],sys.argv[2],sys.argv[3],int(sys.argv[4]),sys.argv[5])
