"""k9.py: the polynomial K9 = t*L(t), L of degree 8 orthogonal to P_7 for the weight t(1-t) on [0,1], L(0) = 1 (exact).
Also: <K9> and the explicit K of order 16 for comparison.  python3 k9.py [PRIME]  (prints coefficients mod PRIME if given)"""
import sys
from sympy import symbols, integrate, Rational, Poly, factor, gcd, diff
t = symbols('t')
def Lpoly(deg):
    cs = symbols('l1:%d' % (deg+1)); L = 1 + sum(c*t**(i+1) for i, c in enumerate(cs))
    from sympy import solve
    eqs = [integrate(t*(1-t)*L*t**a, (t, 0, 1)) for a in range(deg)]
    sol = solve(eqs, cs); return Poly(L.subs(sol), t)
L8 = Lpoly(8); K9 = Poly(t*L8.as_expr(), t)
L7 = Lpoly(7); K8 = Poly(t*L7.as_expr(), t)
if __name__ == '__main__':
    print('K9 =', K9.as_expr()); print('<K9> =', integrate(K9.as_expr(), (t, 0, 1)))
    print('K8 (explicit order 16) =', K8.as_expr(), ' <K8> =', integrate(K8.as_expr(), (t, 0, 1)))
    cs = K9.all_coeffs()  # highest degree first; cs[-1] is the constant term (0, since K9 = t*L8)
    print('constant term of K9:', cs[-1], '; degree:', K9.degree())
    print('coefficients of t^1..t^9 of K9 all nonzero:', all(c != 0 for c in cs[:-1]))
    JK9 = Poly(integrate(K9.as_expr(), (t, 0, t)), t); print('gcd(K9, J K9) =', gcd(K9, JK9).as_expr())
    print('factor K9 =', factor(K9.as_expr()))
    if len(sys.argv) > 1:
        P = int(sys.argv[1]); print('K9 mod %d (coefficients of t^1..t^9):' % P, [int(c.p * pow(c.q, -1, P) % P) for c in reversed(K9.all_coeffs()[:-1])])
