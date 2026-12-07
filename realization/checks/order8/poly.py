"""Exact polynomial facts of order8/PROOF.md, Sections 1 (Step 5) and 2, for symbolic m where possible; written without looking at check_poly.py's method.
Integrals are Beta functions: int t^a (1-t)^(m+b) dt is proportional to a!/((m+b+1)...(m+b+a+1)).   Run: python3 poly.py"""
from sympy import symbols, Rational as R, Poly, factor, expand, simplify, together, numer, integrate, Matrix, cancel, div, isprime
t, c, d, e, m, a = symbols('t c d e m a')
def mom(i, w):
    """int_0^1 t^i (1-t)^w dt, w = m + integer, i an explicit integer"""
    r = R(1)
    for k in range(1, i + 1): r *= R(k)
    for k in range(1, i + 2): r /= (w + k)
    return r
I = lambda f, w: sum(co*mom(k[0], w) for k, co in Poly(expand(f), t).terms())
# --- Section 1
Q = (t - R(1, 2))*(t**2 - t + R(1, 7))
assert all(integrate(expand(Q*t*(1 - t)*t**k), (t, 0, 1)) == 0 for k in range(3))
assert expand(Q - ((2*t - 1)*((2*t - 1)**2 - R(3, 7))/8)) == 0 and expand(Q.subs(t, 1 - t) + Q) == 0
assert Q.subs(t, R(1, 4)) == -R(1, 4)*R(-5, 112) and Q.subs(t, 1) == R(1, 14)
assert factor(integrate(expand(t*(t - c)*(t - e)), (t, 0, c)) - c**3*(2*e - c)/12) == 0
print('Section 1: Q, Q(1/4), Q(1), int_0^c: OK')
# --- Section 2, q = 4: the orthogonal cubic for t (1-t)^(m+1)
n = m + 6; Qm = 24 - 36*n*t + 12*n*(n + 1)*t**2 - n*(n + 1)*(n + 2)*t**3
assert all(simplify(I(Qm*t*t**k, m + 1)) == 0 for k in range(3)); assert expand(Qm.subs(m, 0) + 336*Q) == 0
assert expand(Qm.subs(t, 1) + (m + 2)*(m + 3)*(m + 4)) == 0
print('Q_m orthogonal to P_2 for t(1-t)^(m+1), symbolic m; Q_m(1) =', factor(Qm.subs(t, 1)))
# resultant by the Sylvester matrix, entered by hand
f = Poly(Qm, t).all_coeffs(); g = Poly(expand(8*Qm.subs(t, t/2)), t).all_coeffs()
S = Matrix(6, 6, lambda i, j: (f[j - i] if 0 <= j - i <= 3 else 0) if i < 3 else (g[j - i + 3] if 0 <= j - i + 3 <= 3 else 0))
res = factor(S.det(method='berkowitz')); cub = 17*m**3 - 5*m**2 - 680*m - 1600
print('Res =', res); assert expand(res - 13824*(m + 6)**3*(m + 7)**2*(m + 8)*cub) == 0
assert [x for x in range(17) if (5*x*x + 2) % 17 == 0] == [] and all((cub.subs(m, x) + 5*x*x + 2) % 17 == 0 for x in range(17))
print('cubic at 7, 8:', cub.subs(m, 7), cub.subs(m, 8), '(sign change; one positive root by Descartes: second argument)')
# reciprocal cubic
assert expand(t**3*Qm.subs(t, 1/t) - (24*t**3 - 36*n*t**2 + 12*n*(n + 1)*t - n*(n + 1)*(n + 2))) == 0
# --- hand version without resultant (CHECK_ORDER8.md, Step 8)
# reflected side: kap = (x-d)(x-E), x = 1-t, int_0^d x^(m+1) kap dx = 0  =>  E = d (m+2)/(m+4)
E_ = d*(m + 2)/(m + 4)
assert simplify(d/(m + 4) - (d + E_)/(m + 3) + E_/(m + 2)) == 0
D = (m + 8)*(2*m + 5); C0, D0 = 2*(7*m + 20)/D, 2*(m + 4)*(m + 5)/D
assert simplify(C0/2 + D0*(m + 2)/(m + 4) - 1) == 0 and simplify(3*C0/2 + 1 - D0 - 12/(m + 8)) == 0 and simplify(1 - D0 - 3*m/D) == 0
lhs = C0**2/2 + R(3, 2)*C0*(1 - D0) - 36/((m + 7)*(m + 8))
assert simplify(lhs - ((7*m + 20)*(23*m + 40)/D**2 - 36/((m + 7)*(m + 8)))) == 0
assert expand((7*m + 20)*(23*m + 40)*(m + 7) - 36*(m + 8)*(2*m + 5)**2 - cub) == 0
prod = factor(together(C0**2/2*(1 - D0) - 24/((m + 6)*(m + 7)*(m + 8)))); print('third symmetric function (not needed):', prod)
print('hand version: second symmetric function gives exactly 17m^3-5m^2-680m-1600: OK')
from sympy import factorint
print('values of the cubic:', {k: factorint(int(cub.subs(m, k))) for k in range(6)})
# --- relaxed Step 4 (c_4 = c_5 kept, th free): see relaxed.py
