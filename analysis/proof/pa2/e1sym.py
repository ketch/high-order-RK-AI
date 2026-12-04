import sympy as sp
t,c,nu=sp.symbols('t c nu')
def mom(k): return sp.factorial(k)/sp.prod([nu+i for i in range(1,k+2)])
def L(f):
    p=sp.Poly(sp.expand(f),t); return sum(co*mom(mo[0]) for mo,co in zip(p.monoms(),p.coeffs()))
hs_=sp.symbols('h0:4'); h=sum(hs_[i]*t**(i+1) for i in range(4))
Tm=sp.Matrix([[sp.cancel(sp.diff(L((t-c)*h*t**j),v)) for v in hs_] for j in range(3)])
# null vector via 3x3 minors (cofactors)
nv=[(-1)**k*sp.factor(Tm[:, [i for i in range(4) if i!=k]].det(method='berkowitz')) for k in range(4)]
g=sp.gcd_list(nv); nv=[sp.cancel(e/g) for e in nv]
hc=sum(nv[i]*t**(i+1) for i in range(4))
Jh=sp.integrate(hc,(t,0,t))
row=lambda f: [sp.cancel(L(t**k*f)) for k in range(3)]
q=sp.Matrix(row(hc)).cross(sp.Matrix(row(Jh)))
for nm,f in (('t3',t**5),('t2',t**4)):
    e=sp.factor(sp.cancel(sum(q[k]*L(t**k*f) for k in range(3))))
    print(nm,e)
