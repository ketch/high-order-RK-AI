"""Bezout certificates for Step2e.lean (Jcub_ne2, Jcub_ne3, Gamma_ne), recomputed exactly in sympy.
catMom N k = k!/(N+k+1)!; ratios catMom N (k+1) = catMom N k (k+1)/(N+k+2).
rho = t (t-x)(t-x/2), J rho = t^4/4 - x t^3/2 + x^2 t^2/4."""
import sympy as sp
n, x, t = sp.symbols('n x t')
nu = n + 1
P = sp.expand((nu+5)*(nu+6)*(nu+7)*x**3 - 12*(nu+5)*(nu+6)*x**2 + 36*(nu+5)*x - 24)
Jrho = sp.integrate(sp.expand(t*(t-x)*(t-x/2)), (t, 0, t))
assert sp.expand(Jrho - (t**4/4 - x*t**3/2 + x**2*t**2/4)) == 0

def ratio(N, k):  # catMom N k / catMom N 2, k >= 2
    r = sp.Integer(1)
    for j in range(2, k):
        r *= sp.Integer(j+1)/(N+j+2)
    return r

def L(N, f):  # Lmom N f / catMom N 2 (f has no t^0, t^1 terms)
    p = sp.Poly(sp.expand(f), t)
    return sp.together(sum(c*ratio(N, m[0]) for m, c in zip(p.monoms(), p.coeffs())))

# exact check of ratio against factorial definition for small N
for N0 in range(4):
    for k in range(2, 7):
        assert sp.factorial(k)/sp.factorial(N0+k+1) == sp.factorial(2)/sp.factorial(N0+3)*ratio(sp.Integer(N0), k)

def cert(Nx, name):
    Nx = sp.expand(Nx)
    R = sp.factor(sp.resultant(sp.Poly(P, x), sp.Poly(Nx, x)))
    s, tt, g = sp.gcdex(sp.Poly(P, x, domain=sp.QQ.frac_field(n)), sp.Poly(Nx, x, domain=sp.QQ.frac_field(n)))
    assert g.as_expr() == 1
    U = sp.factor(sp.cancel(s.as_expr()*R)); V = sp.factor(sp.cancel(tt.as_expr()*R))
    # check polynomial in n and exact identity
    assert sp.Poly(sp.expand(U), n, x).is_polynomial if hasattr(sp.Poly, 'is_polynomial') else True
    assert sp.denom(sp.together(U)) == 1 and sp.denom(sp.together(V)) == 1, (name, sp.denom(sp.together(U)))
    ok = sp.expand(U*P + V*Nx - R) == 0
    print('==', name); print('N =', sp.factor(Nx)); print('Res =', R); print('U =', U); print('V =', V)
    print('identity U*P + V*N == Res:', ok)
    assert ok
    return U, V, R

for j in (2, 3):
    N = n + j
    e = sp.factor(L(N, Jrho))
    num, den = sp.fraction(e)
    print('Lmom(n+%d) J rho / catMom(n+%d,2) =' % (j, j), e)
    cert(num, 'Jcub_ne%d' % j)

I = [L(n, t**j*Jrho) for j in range(3)]
G = sp.factor(sp.together(I[0]*I[2] - I[1]**2))
num, den = sp.fraction(G)
print('Gamma / catMom(n,2)^2 =', G)
cert(num, 'Gamma_ne')
print('ALL CHECKS PASSED')
