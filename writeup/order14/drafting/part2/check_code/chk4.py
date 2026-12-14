import sympy as sp
t,b,lam=sp.symbols('t beta lam')
def J(p): return sp.integrate(p,(t,0,t))
def B(f,g): return sp.integrate(sp.expand(sp.sympify(f)*sp.sympify(g).subs(t,1-t)),(t,0,1))
for m in (1,2):
    F={m:sp.Integer(1)}
    for i in range(m,5): F[i+1]=sp.factor((i-5)*(i+8-b)/((i+1)*(i+1-m))*F[i])
    Fp=sum(F[i]*t**i for i in F)
    al=-(m+1); de=7*(6-b)
    r=sp.expand(t*(t-1)*Fp-(al+b*t)*J(Fp)-de*J(J(Fp)))
    print('m',m,'resid',sp.simplify(r),'F5',sp.factor(F[5]))
    # physical f_i = lam^{5-i} F_i
    f=sum(lam**(5-i)*F[i]*t**i for i in F)
    rows=[(0,1),(1,1),(0,2),(1,2),(0,3)]
    def op(a,d):
        p=f
        for _ in range(d): p=J(p)
        return sp.expand(t**a*p)
    M=sp.Matrix([[B(op(a,d),t**j) for j in range(1,6)] for (a,d) in rows])
    dt=sp.factor(M.det())
    print('  det factor:',sp.factor_list(dt)[0], [(sp.Poly(fa,b,lam).total_degree(),sp.degree(fa,lam),e) for fa,e in sp.factor_list(dt)[1]])
    fl=sp.factor_list(dt)[1]
    big=max(fl,key=lambda fe: sp.Poly(fe[0],b,lam).total_degree())[0]
    print('  lc in lam', sp.Poly(big,lam).LC())
