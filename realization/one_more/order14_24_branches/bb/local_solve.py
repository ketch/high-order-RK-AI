"""The local scalar identity (README Sec. 9) with f_1 = 1 is linear in (f_2..f_6, beta) for fixed
(z, y, s): print the 6x6 matrix, its determinant and the degrees of the Cramer numerators."""
import sympy as S
z, y, s, be = S.symbols('z y s be')
f = [0, 1] + list(S.symbols('f2:7'))
t = S.Symbol('t')
K = t - 27*t**2 + 225*t**3 - 825*t**4 + 1485*t**5 - 1287*t**6 + 429*t**7
F = sum(f[i]*t**i for i in range(7))
df = S.diff(F, t)
v = S.expand((t - z)*df + z*df.subs(t, 0)*S.diff(K, t))
red = lambda u: S.diff(u, t).subs(t, 0)*K - u
rel = S.expand(t*v + y*red(v) + s*t*F + y*s*red(F) - be*S.integrate(F, (t, 0, t)))
rows = [rel.coeff(t, m) for m in range(2, 8)]
unk = list(S.symbols('f2:7')) + [be]
A = S.Matrix([[S.diff(r, u) for u in unk] for r in rows])
b0 = S.Matrix([-r.subs({u: 0 for u in unk}) for r in rows])
S.pprint(A)
d = S.factor(A.det())
print('det =', d)
print('rhs =', list(b0))
