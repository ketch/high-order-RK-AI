# (A) 5-stage tail 7..11: v' (h', on 7..11) and v (h_c, on 8..11), Krylov basis e_i = A^i v'
import sympy as sp, itertools, sys
m=int(sys.argv[1]); out=sys.argv[2]; variant=sys.argv[3] if len(sys.argv)>3 else 'full'
t,c=sp.symbols('t c')
def mom(k): return sp.Rational(sp.factorial(k)*sp.factorial(m),sp.factorial(m+k+1))
def L(f):
    f=sp.expand(f)
    if f==0: return sp.Integer(0)
    p=sp.Poly(f,t); return sum(co*mom(mo[0]) for mo,co in zip(p.monoms(),p.coeffs()))
J=lambda f: sp.integrate(f,(t,0,t))
hs_=sp.symbols('h0:4'); h=sum(hs_[i]*t**(i+1) for i in range(4))
Tm=sp.Matrix([[sp.diff(L((t-c)*h*t**j),v) for v in hs_] for j in range(3)])
hv=Tm.nullspace()[0]; hc=sp.expand(sum(sp.cancel(hv[i])*t**(i+1) for i in range(4)))
hc=sp.expand(hc*sp.lcm([sp.denom(sp.together(e)) for e in sp.Poly(hc,t).coeffs()]))
g=sp.symbols('g0:4'); hp=sum(g[i]*t**(i+1) for i in range(4))
X,rho,z=sp.symbols('X rho z')
T=sp.zeros(5); tv=[]
for i in range(5):
    for j in range(i+1):
        s=sp.Symbol('t%d%d'%(i,j)); T[i,j]=s; tv.append(s)
N=sp.zeros(5)
for k in range(4): N[k+1,k]=1
ell=sp.Matrix([[L(hp),L(J(hp)),L(J(J(hp))),L(J(J(J(hp)))),X]])
e0=sp.Matrix([1,0,0,0,0]); vh=sp.Matrix([0,1,rho,rho**2,rho**3])
eqs=[T[1,1]-c]   # c = c_8
for k in range(4):
  for w in itertools.product('AC',repeat=k):
    M=sp.eye(5); f1=hp; f2=hc
    for Z in reversed(w):
        M=(N if Z=='A' else T)*M
        f1=J(f1) if Z=='A' else sp.expand(t*f1); f2=J(f2) if Z=='A' else sp.expand(t*f2)
    if 'C' in w and variant!='ctl': eqs.append(sp.expand((ell*M*e0)[0]-L(f1)))
    eqs.append(sp.expand((ell*M*vh)[0]-L(f2)))
eqs=[e for e in eqs if e!=0]
pass
eqs=[sp.expand(e.subs({g[3]:0})) for e in eqs] if variant in ('full','ctl') else eqs
sat=sp.expand(z*X*(1-c)*(1-T[4,4])-1); eqs.append(sat)
vars_=tv+[X,rho,c,g[0],g[1],g[2]]+([] if variant in ('full','ctl') else [g[3]])+[z]
eqs=[sp.Poly(e*sp.lcm([sp.denom(co) for co in sp.Poly(e,*vars_).coeffs()]),*vars_).as_expr() for e in eqs]
with open(out,'w') as fo:
    fo.write(','.join(str(v) for v in vars_)+'\n1073741827\n')
    s=[str(sp.expand(e)).replace('**','^') for e in eqs]
    for q in s: assert '(' not in q
    fo.write(',\n'.join(s)+'\n')
print(len(vars_),'vars',len(eqs),'eqs, max deg',max(sp.Poly(e,*vars_).total_degree() for e in eqs))
