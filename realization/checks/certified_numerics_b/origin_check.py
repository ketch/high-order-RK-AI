"""origin_check.py (checker B): are the calibration systems of certified_numerics/calib/ the systems of
realization/one_more/order16_30b?  Formulas retyped from order16_30b/kindA.sing.py (state I alpha) and
order16_30b/kindB.py, logs/kindB.log (exact over Q, sympy)."""
import sympy as S
b, a, u, k, s = S.symbols('b a u k s')
# ---- kind A, I alpha: Q_j = P(j) u^j m_j, m = (b, a, 6, 12, 20, 30), P(j) = (j+1)(j+2)(j+3)(j+4)
P = lambda j: (j + 1) * (j + 2) * (j + 3) * (j + 4)
m = [b, a, 6, 12, 20, 30]
Q = {j: P(j) * u**j * m[j - 1] for j in range(1, 7)}
D = [S.expand(Q[j + 3] - 3 * Q[j + 2] + 3 * Q[j + 1] - Q[j]) for j in (1, 2, 3)]
E = [9*a*u - b + 168*u**3 - 126*u**2, -a + 168*u**3 - 168*u**2 + 42*u, 30*u**3 - 36*u**2 + 12*u - 1]   # calib file
for i in range(3):
    print('I alpha, third difference %d / calib E%d =' % (i + 1, i + 1), S.factor(S.cancel(D[i] / E[i])))
A = (Q[3] - 2 * Q[2] + Q[1]) / 2; B = Q[2] - Q[1] - 10 * A; C = Q[1] - 20 * A - 5 * B
ex = {'q3^2-3q2q4': (B**2 - 3 * A * C, 288*a**2*u**2 - 99*a*b*u - 3150*a*u**3 + 9*b**2 + 504*b*u**2 + 8820*u**4),
      'q2': (A, -6*a*u + b + 42*u**2), 'q4': (C, -105*a*u + 21*b + 630*u**2)}
for nm, (orig, cal) in ex.items():
    print('I alpha, %s original / calib =' % nm, S.factor(S.cancel(S.expand(orig) / cal)))
# ---- kind B, branch 1
c = 8*s**3 - (21 + 14*k)*s**2 + (14 + 42*k)*s - 35*k
cal_c = 8*s**3 - 21*s**2 - 14*k*s**2 + 14*s + 42*k*s - 35*k
cal_cs = 24*s**2 - 42*s - 28*k*s + 14 + 42*k
w9main_log = 18*k**2*s**3 - 78*k**2*s**2 + 102*k**2*s - 35*k**2 - 27*k*s**3 + 117*k*s**2 - 170*k*s + 70*k + 3*s**3
w9main_cal = 18*k**2*s**3 - 78*k**2*s**2 + 102*k**2*s - 35*k**2 - 27*k*s**3 + 117*k*s**2 - 170*k*s + 70*k + 3*s**3
print('kind B: c == calib cubic:', S.expand(c - cal_c) == 0, '; dc/ds == calib cubic_s:', S.expand(S.diff(c, s) - cal_cs) == 0,
      '; w9 main factor (kindB.log) == calib extra:', S.expand(w9main_log - w9main_cal) == 0)
# c = 1680 I3_s(g)/s^4 with g = t(t-1)(t-1/2)(t-k), I3_s = triple integral from 0 to s (as asserted in kindB.py), retyped:
t = S.symbols('t'); g = t*(t - 1)*(t - S.Rational(1, 2))*(t - k)
I3 = S.integrate(S.integrate(S.integrate(g, (t, 0, t)), (t, 0, t)), (t, 0, s))
print('kind B: 1680*I3_s(g) - s^4*c =', S.expand(1680 * I3 - s**4 * c))
