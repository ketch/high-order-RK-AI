"""Small exact facts over Q used in NOTES.md (sympy)."""
import sympy as S
t = S.symbols('t')
K = t - 27*t**2 + 225*t**3 - 825*t**4 + 1485*t**5 - 1287*t**6 + 429*t**7
B = lambda f, g: S.integrate(S.expand(f * g.subs(t, 1 - t)), (t, 0, 1))
J = lambda f: S.integrate(f, (t, 0, t))
print('B(K, t^j), j = 1..6:', [B(K, t**j) for j in range(1, 7)], '  B(K, 1) =', B(K, S.Integer(1)), "  K'(0) =", S.diff(K, t).subs(t, 0))
f = sum(S.Symbol('a%d' % i) * t**i for i in range(1, 7)); g = sum(S.Symbol('b%d' % i) * t**i for i in range(0, 7))
print('tJ - Jt = J^2 on V_6:', S.expand(t * J(f) - J(t * f) - J(J(f))) == 0)
print('B(Jf, g) = B(f, Jg):', S.expand(B(J(f), g) - B(f, J(g))) == 0, '  B(tf, g) = B(f, (1-t) g):', S.expand(B(t * f, g) - B(f, (1 - t) * g)) == 0)
