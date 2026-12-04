import sympy as sp, sys
t,c,c6,c7,x,y,al,be=sp.symbols('t c c6 c7 x y alpha beta')
m=int(sys.argv[1])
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
row=lambda f: [L(t**k*f) for k in range(3)]
q=sp.Matrix(row(hc)).cross(sp.Matrix(row(J(hc))))
q=sp.expand(q/sp.gcd(list(q)))
rc=lambda f: sum(q[k]*L(t**k*f) for k in range(3))   # ∫ r_c f, r_c=(1-t)^m (q0+q1 t+q2 t^2)
print('q_c =',[sp.factor(e) for e in q])
for name,h1 in [('t3',t**3),('t2',t**2),('pm',t*(t-x)*(2*t-x)),('L12',t+y*t**2),('L23',t**2+y*t**3)]:
    E1=sp.factor(rc(J(J(h1))))
    E2=sp.factor(rc((t-c7)*J(h1)))
    E3=sp.factor(rc(J((t-c6)*h1)))
    E5=sp.factor(rc((t-c6)*(t-c7)*h1))
    # h_c in span{J h1, (t-c6) h1}: rank condition of 3 coefficient vectors in span{t..t^4}
    M=sp.Matrix([[sp.Poly(f,t).coeff_monomial(t**k) for k in range(1,5)] for f in (hc,J(h1),sp.expand((t-c6)*h1))])
    minors=[sp.factor(M.extract([0,1,2],cols).det()) for cols in ([0,1,2],[0,1,3],[0,2,3],[1,2,3])]
    print('==',name); print(' E1:',E1); print(' E2:',E2); print(' E3:',E3); print(' E5:',E5)
    import pickle; pickle.dump((E1,E2,E3,E5,minors),open('couple_%s_m%d.pkl'%(name,m),'wb'))
