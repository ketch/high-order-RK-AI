"""roots.py (checker B): numerical values (sympy, 30 digits) of the exact zeros found in calib_check.py, for comparison
with the certified boxes of certified_numerics/logs/calibB_and_loc.log and calibA.log.  Informative only [N]."""
import sympy as S
k, s, u = S.symbols('k s u')
e = 8*s**4 - 48*s**3 + 109*s**2 - 105*s + 35          # eliminant of kind B branch 1 (logs/calib_kindB_br1.log)
cs = 24*s**2 - 42*s - 28*k*s + 14 + 42*k               # c_s = 0 gives k = (24 s^2 - 42 s + 14)/(28 s - 42)
print('kind B br1: eliminant irreducible over Q:', len(S.factor_list(e)[1]) == 1, '; real roots:', len(S.real_roots(e)))
for r in S.Poly(e, s).nroots(n=30):
    print('  s =', r, ' k =', S.N(((24*s**2 - 42*s + 14)/(28*s - 42)).subs(s, r), 30))
E3 = 30*u**3 - 36*u**2 + 12*u - 1
print('kind A I alpha: E3 irreducible:', len(S.factor_list(E3)[1]) == 1, '; real roots:', len(S.real_roots(E3)), S.Poly(E3, u).nroots(n=20))
