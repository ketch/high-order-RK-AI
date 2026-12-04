# Option 1+2 line cases: 4-stage middle 6..9 seen by two-kill u2 (cost 1, support 1..9) and v1 (cost 2, vanishing 2..5)
import sympy as sp, itertools, sys, pickle
m=int(sys.argv[1]); name=sys.argv[2]; out=sys.argv[3]
t,c,c6,c7,x,y=sp.symbols('t c c6 c7 x y')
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
# two-kill weight r_u=(1-t)^m (p0+p1 t): ∫ r_u J^2 h_c = 0 (and the second condition is dependent)
a0=L(J(J(hc))); a1=L(t*J(J(hc)))
p0,p1=sp.expand(a1),sp.expand(-a0)
var=sys.argv[4] if len(sys.argv)>4 else 'full'
P0,P1,c8,c9=sp.symbols('P0 P1 c8 c9')
if var in ('gen','cc'): p0,p1=1,P1
ru=lambda f: sp.expand(p0*L(f)+p1*L(t*f))
h1={'L12':t+y*t**2,'L23':t**2+y*t**3,'pm':t*(t-x)*(2*t-x),'t2':t**2,'t3':t**3}[name]
ext={'L12':[y],'L23':[y],'pm':[x],'t2':[],'t3':[]}[name]
E1,E2,E3,E5,minors=pickle.load(open('couple_%s_m%d.pkl'%(name,m),'rb'))
ceq=[sp.numer(sp.together(e)) for e in (E1,E2,E3,E5)]+[sp.numer(sp.together(e)) for e in minors]
A=sp.zeros(4); av=[]
for i in range(4):
    for j in range(i):
        s=sp.Symbol('a%d%d'%(i,j)); A[i,j]=s; av.append(s)
C=sp.diag(c6,c7,c,c) if var in ('full','noc','cc') else sp.diag(c6,c7,c8,c9)
u=sp.Matrix(sp.symbols('u0:4')); v=sp.Matrix([1]+list(sp.symbols('v1:4')))
eqs=list(ceq) if var=='full' else []
for k in range(4):
  for w in itertools.product('AC',repeat=k):
    M=sp.eye(4); f=h1
    for Z in reversed(w):
        M=(A if Z=='A' else C)*M; f=J(f) if Z=='A' else sp.expand(t*f)
    eqs.append(sp.expand((u.T*M*v)[0]-ru(f)))
z=sp.Symbol('z'); eqs.append(sp.expand(z*(1-c)-1))
vars_=av+list(u)+list(v[1:])+[c6,c7]+ext+[c,z]+([P1] if var in ('gen','cc') else [])+([c8,c9] if var in ('gen','ru') else [])
eqs=[e for e in eqs if e!=0]
eqs=[sp.Poly(e*sp.lcm([sp.denom(co) for co in sp.Poly(e,*vars_).coeffs()]),*vars_).as_expr() for e in eqs]
with open(out,'w') as fo:
    fo.write(','.join(str(v) for v in vars_)+'\n1073741827\n')
    s=[str(sp.expand(e)).replace('**','^') for e in eqs]
    for q in s: assert '(' not in q
    fo.write(',\n'.join(s)+'\n')
print(out,len(vars_),'vars',len(eqs),'eqs')
