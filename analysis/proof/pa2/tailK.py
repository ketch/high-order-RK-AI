import sympy as sp, itertools, sys
t,c,mu,nu,c10,c11=sp.symbols('t c mu nu c10 c11')
m=int(sys.argv[1])
def mom(k): return sp.Rational(sp.factorial(k)*sp.factorial(m),sp.factorial(m+k+1))
def L(f):
    f=sp.expand(f)
    if f==0: return 0
    p=sp.Poly(f,t); return sum(co*mom(mo[0]) for mo,co in zip(p.monoms(),p.coeffs()))
hs_=sp.symbols('h0:4'); h=sum(hs_[i]*t**(i+1) for i in range(4))
Tm=sp.Matrix([[sp.diff(L((t-c)*h*t**j),v) for v in hs_] for j in range(3)])
hv=Tm.nullspace()[0]; hc=sp.expand(sum(sp.cancel(hv[i])*t**(i+1) for i in range(4)))
hc=sp.expand(hc*sp.lcm([sp.denom(sp.together(e)) for e in sp.Poly(hc,t).coeffs()]))
N=sp.zeros(4); 
for k in range(3): N[k+1,k]=1
T=sp.Matrix([[c,0,0,0],[0,c,0,0],[0,mu,c10,0],[0,0,nu,c11]])
def J(f): return sp.integrate(f,(t,0,t))
ell=sp.Matrix([[L(hc) if j==0 else None for j in range(4)]])
ell=sp.Matrix([[L(sp.expand(sp.Lambda(t,hc)(t))) ]])
H=[]; f=hc
for j in range(4): H.append(sp.factor(L(f))); f=J(f)
ell=sp.Matrix([H])
eqs=[]
for k in range(1,4):
  for w in itertools.product('AC',repeat=k):
    M=sp.eye(4); f=hc
    for Z in reversed(w):
        M=(N if Z=='A' else T)*M; f = J(f) if Z=='A' else sp.expand(t*f)
    e=sp.factor(sp.simplify((ell*M)[0,0]-L(f)))
    if e!=0: eqs.append((''.join(w),e))
print('H=',H)
for w,e in eqs: print(w,':',e)
