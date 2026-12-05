"""Exact checks of the algebraic part-d stub statements (Step0/1/2e/3 files).
Lmom N f = sum_k f_k * k!/(N+k+1)!  (catMom), symbolic in n via sympy."""
import sympy as sp
n, x, y, c8, al, be, ga = sp.symbols('n x y c8 alpha beta gamma')
t = sp.symbols('t')

def catMom(N, k):
    # k!/(N+k+1)! = k! / prod ; use rf: (N+1)_(k+1) * N!  -> normalize by N! (homogeneous checks only
    # when same N); here we return k!/((N+1)(N+2)...(N+k+1)) * 1/N!  with symbolic N via gamma
    return sp.factorial(k) / sp.gamma(N + k + 2)

def Lmom(N, f):
    p = sp.Poly(sp.expand(f), t)
    return sp.simplify(sum(c * catMom(N, m[0]) for m, c in zip(p.monoms(), p.coeffs())))

def J(f):
    return sp.integrate(sp.expand(f), (t, 0, t))

def gsimp(e):
    return sp.simplify(sp.gammasimp(e))

ok = True
cub = al*t + be*t**2 + ga*t**3
# A1c: 3x3 system determinant nonzero
eqs = [gsimp(Lmom(n+j, cub) * sp.gamma(n+j+5)) for j in (1, 2, 3)]
M = sp.Matrix([[sp.expand(e).coeff(v) for v in (al, be, ga)] for e in eqs])
d = sp.factor(M.det()); print('A1c det (cleared):', d); ok &= d != 0
# A1d
e3 = gsimp(Lmom(n+3, cub)*sp.gamma(n+8)); e4 = gsimp(Lmom(n+4, cub)*sp.gamma(n+9))
sol = sp.solve([e3, e4], [al, be], dict=True)[0]
c1 = sp.simplify(sol[al]*(n+7)*(n+8) - 6*ga); c2 = sp.simplify(sol[be]*(n+8) + 6*ga)
print('A1d:', c1, c2); ok &= c1 == 0 and c2 == 0
# lin_eqs: Lmom(q*J(cub)) form
q0, q1, q2 = sp.symbols('q0 q1 q2'); q = q0 + q1*t + q2*t**2
m = lambda k: Lmom(n, q*t**k)
r3 = sp.simplify(gsimp(Lmom(n, q*J(cub)) - (al*m(2)/2 + be*m(3)/3 + ga*m(4)/4)))
print('lin_eqs (3):', r3); ok &= r3 == 0
# A2e3/A2e4 via resultants with P_{n+1}
nu = n + 1
P = (nu+5)*(nu+6)*(nu+7)*x**3 - 12*(nu+5)*(nu+6)*x**2 + 36*(nu+5)*x - 24
rho = t*(t - x)*(t - x/2)
for N in (n+2, n+3):
    N2 = sp.numer(sp.together(gsimp(Lmom(N, J(rho)) * sp.gamma(N+1))))
    R = sp.factor(sp.resultant(sp.Poly(P, x), sp.Poly(N2, x)))
    print('A2e3 N =', N, 'resultant:', R)
I = [gsimp(Lmom(n, t**j * J(rho)) * sp.gamma(n+1)) for j in range(3)]
G = sp.numer(sp.together(sp.simplify(I[0]*I[2] - I[1]**2)))
print('A2e4 resultant:', sp.factor(sp.resultant(sp.Poly(P, x), sp.Poly(G, x))))
# A3d: monomials, rows R2 (G1=G2=0), R3 (G2=G3=0) give different y
for dd in (1, 2, 3):
    g = (t - y)*t**dd
    ys = [sp.solve(gsimp(Lmom(n+j, g)*sp.gamma(n+j+dd+3)), y)[0] for j in (1, 2, 3)]
    print('A3d d=%d y_j:' % dd, ys, sp.simplify(ys[0]-ys[1]), sp.simplify(ys[1]-ys[2]))
    ok &= sp.simplify(ys[0]-ys[1]) != 0 and sp.simplify(ys[1]-ys[2]) != 0
# hJ2Fam check
for name, h, j2 in [('geo', t*(t-x)*(2*t-x), t**5/10 - x*t**4/4 + x**2*t**3/6),
                    ('m4', t*(t-x), t**4/12 - x*t**3/6), ('m1', t**2*(t-x), t**5/20 - x*t**4/12)]:
    r = sp.expand(J(J(h)) - j2); print('hJ2Fam', name, r); ok &= r == 0
# families: H2 non-monomial -> m1, H4 -> m4, H5 -> geo with kappa = gamma/2
print('H5 form:', sp.expand(ga*x**2/2*t - 3*ga*x/2*t**2 + ga*t**3 - ga/2*t*(t-x)*(2*t-x)))
print('ALL OK' if ok else 'FAILURE')
