"""x2a.py: x' = 2, case X1 (D Q/U spanned by derivatives of U), subcase (a) of NOTES Section 4:
U = <w, g>, g = (E - r) w, w_(m+1)/w_m = (m-d)(m+d-r-dl)/(c (m+1)(m-r+1)), c = 1.
W = U + <w', g'> + <w'' + a1 w' + a2 g', g'' + b1 w' + b2 g'>.
Condition: t w_h - mu (t - 1) w_h' in Q = Q_1(U) (or (t-1) w_h' in Q, mu = oo).  Solve over Q-bar with sympy.
usage: python3 -B x2a.py r d"""
import sys
import sympy as sp
t = sp.Symbol('t')
r, d = int(sys.argv[1]), int(sys.argv[2])
dl, a1, a2, b1, b2, mu = sp.symbols('dl a1 a2 b1 b2 mu')
c = 1
wc = {r: sp.Integer(1)}
for m in range(r, d):
    wc[m + 1] = sp.factor(wc[m] * (m - d) * (m + d - r - dl) / (c * (m + 1) * (m - r + 1)))
w = sum(wc[m] * t**m for m in wc)
g = sp.expand(t * sp.diff(w, t) - r * w)
J = lambda p: sp.integrate(p, (t, 0, t))
Qg = [w, g, J(w), J(g), t * w, t * g]
D = sp.diff
wh = D(w, t, 2) + a1 * D(w, t) + a2 * D(g, t)
whp = D(g, t, 2) + b1 * D(w, t) + b2 * D(g, t)
def cond(F):
    qs = sp.symbols('q0:6')
    E = sp.Poly(sp.expand(F - sum(q * p for q, p in zip(qs, Qg))), t).all_coeffs()
    return [sp.together(e) for e in E], list(qs)
for label, F in (('mu', t * wh - mu * (t - 1) * whp), ('oo', (t - 1) * whp)):
    eqs, qs = cond(F)
    eqs = [sp.numer(e) for e in eqs if e != 0]
    eqs += [sp.numer(sp.together(wh.subs(t, 0))), sp.numer(sp.together(whp.subs(t, 0)))] if label == 'mu' else [sp.numer(sp.together(whp.subs(t, 0)))]
    G = sp.groebner(eqs, *qs, a1, a2, b1, b2, mu, dl, order='lex') if label == 'mu' else sp.groebner(eqs, *qs, b1, b2, dl, order='lex')
    print(label, 'r', r, 'd', d, 'groebner last:', [sp.factor(x) for x in list(G)[-3:]], flush=True)
