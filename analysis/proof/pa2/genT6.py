# Option-1 tail of (A): stages 6..11, Krylov basis e_i = A^i v1 (v1 = right cut, words<=2, vanishing on 2..5),
# b^T w v1 = L(w.h1) for |w|<=4.  Unknowns T (6x6 lower), X5 = b^T A^5 v1, h1-family params.
import sympy as sp, itertools, sys
m=int(sys.argv[1]); mode=sys.argv[2]; out=sys.argv[3]; sat=(sys.argv[4]!='nosat') if len(sys.argv)>4 else True
t,x,y,X5,z=sp.symbols('t x y X5 z'); g=sp.symbols('g1:4')
def mom(k): return sp.Rational(sp.factorial(k)*sp.factorial(m),sp.factorial(m+k+1))
def L(f):
    f=sp.expand(f)
    if f==0: return sp.Integer(0)
    p=sp.Poly(f,t); return sum(co*mom(mo[0]) for mo,co in zip(p.monoms(),p.coeffs()))
J=lambda f: sp.integrate(f,(t,0,t))
h1={'pm':t*(t-x)*(2*t-x),'t2':t**2,'t3':t**3,'L12':t+y*t**2,'L23':t**2+y*t**3,'gen':g[0]*t+g[1]*t**2+g[2]*t**3}[mode]
pv={'pm':[x],'t2':[],'t3':[],'L12':[y],'L23':[y],'gen':list(g)}[mode]
T=sp.zeros(6); tv=[]
for i in range(6):
    for j in range(i+1):
        s=sp.Symbol('t%d%d'%(i,j)); T[i,j]=s; tv.append(s)
N=sp.zeros(6)
for k in range(5): N[k+1,k]=1
ell=[]; f=h1
for k in range(5): ell.append(L(f)); f=J(f)
ell=sp.Matrix([ell+[X5]])
e0=sp.zeros(6,1); e0[0]=1
eqs=[]
zcase=sys.argv[5] if len(sys.argv)>5 else 'none'
if zcase!='none':
    zeta=sp.symbols('zeta1:6'); zv=sp.Matrix([0]+list(zeta))
    gz=sp.symbols('gz1:4'); hz=({'3':gz[0]*t+gz[1]*t**2+t**3,'2':gz[0]*t+t**2,'1':t} if mode!='t2' else {'3':gz[0]*t+gz[1]*t**2+t**4,'2':gz[0]*t+t**2,'1':t})[zcase]
    for k in range(4):
      for w in itertools.product('AC',repeat=k):
        M=sp.eye(6); f=hz
        for Z in reversed(w):
            M=(N if Z=='A' else T)*M; f=J(f) if Z=='A' else sp.expand(t*f)
        eqs.append(sp.expand((ell*M*zv)[0]-L(f)))
    zfree=list(zeta)+{'3':[gz[0],gz[1]],'2':[gz[0]],'1':[]}[zcase]
else: zfree=[]
for k in range(5):
  for w in itertools.product('AC',repeat=k):
    if 'C' not in w: continue
    M=sp.eye(6); f=h1
    for Z in reversed(w):
        M=(N if Z=='A' else T)*M; f=J(f) if Z=='A' else sp.expand(t*f)
    eqs.append(sp.expand((ell*M*e0)[0]-L(f)))
vars_=tv+[X5]+pv+zfree
if sat:
    s=z*X5*(1-T[5,5])*(x if mode=='pm' else 1)-1; eqs.append(sp.expand(s)); vars_=vars_+[z]
eqs=[e for e in eqs if e!=0]
if out.endswith('.ms'):
    eqs=[sp.Poly(e*sp.lcm([sp.denom(co) for co in sp.Poly(e,*vars_).coeffs()]),*vars_).as_expr() for e in eqs]
    with open(out,'w') as fo:
        fo.write(','.join(str(v) for v in vars_)+'\n1073741827\n')
        s=[str(sp.expand(e)).replace('**','^') for e in eqs]
        for q in s: assert '(' not in q
        fo.write(',\n'.join(s)+'\n')
    print(mode,len(vars_),'vars',len(eqs),'eqs, maxdeg',max(sp.Poly(e,*vars_).total_degree() for e in eqs))
else:
    import pickle; pickle.dump((vars_,eqs),open(out,'wb'))
