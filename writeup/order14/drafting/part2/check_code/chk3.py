import sympy as sp
t=sp.symbols('t')
def J(p): return sp.integrate(p,(t,0,t))
def coeffs(p,lo,hi): 
    p=sp.Poly(sp.expand(p),t); return [p.coeff_monomial(t**i) for i in range(lo,hi+1)]
z=sp.symbols('z')
# Section 7 recurrence F_{i+1}=(5-i)(1+(i-1)z)/(2i(i+1)) F_i
F={1:sp.Integer(1)}
for i in range(1,5): F[i+1]=sp.factor((5-i)*(1+(i-1)*z)/(2*i*(i+1))*F[i])
print('F',F)
Fp=sum(F[i]*t**i for i in F)
cols=[Fp,J(Fp),t**2*Fp,t*J(Fp),J(J(Fp))]
M=sp.Matrix([coeffs(c,1,5) for c in cols]).T
print('det first five rows', sp.factor(M.det()))
K=t-27*t**2+225*t**3-825*t**4+1485*t**5-1287*t**6+429*t**7
for d in range(7,12):
    zz=sp.Rational(1,d); sig=-2*d
    Fd=sp.expand(Fp.subs(z,zz))
    f=sp.expand(Fd.subs(t,t*sig)/sig)
    print(d,'f coeffs',coeffs(f,1,5))
    Q2=[f,t*f,t**2*f,J(f),t*J(f),J(J(f)),K]
    MM=sp.Matrix([coeffs(c,1,7) for c in Q2]).T
    print('   rank Q2(f)+K:',sp.Matrix([coeffs(c,1,7) for c in Q2[:6]]).T.rank(), MM.rank())
