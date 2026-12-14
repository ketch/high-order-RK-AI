import sympy as sp
t,b=sp.symbols('t beta')
def J(p): return sp.integrate(p,(t,0,t))
for m in (1,2):
    F={m:sp.Integer(1)}
    for i in range(m,5): F[i+1]=sp.factor((i-5)*(i+8-b)/((i+1)*(i+1-m))*F[i])
    Fp=sum(F[i]*t**i for i in F)
    cols=[t*sp.diff(Fp,t),Fp,t*Fp,J(Fp)]
    M=sp.Matrix([[sp.Poly(sp.expand(c),t).coeff_monomial(t**k) for c in cols] for k in range(1,7)])
    g=None
    for rows in __import__('itertools').combinations(range(6),4):
        d=sp.factor(M.extract(list(rows),[0,1,2,3]).det())
        g=d if g is None else sp.gcd(g,d)
    print(m,'gcd of 4x4 minors',sp.factor(g))
    # (t^2-t)F' in S_F?
    cols2=[(t**2-t)*sp.diff(Fp,t),Fp,t*Fp,J(Fp)]
    M2=sp.Matrix([[sp.Poly(sp.expand(c),t).coeff_monomial(t**k) for c in cols2] for k in range(1,7)])
    print('  rank (t^2-t)F\' with S_F', M2.rank(simplify=True))
