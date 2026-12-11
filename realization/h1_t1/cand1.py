"""cand1.py: build a candidate of x2a.py (case mu = oo) exactly over Q.  usage: r d dl a1 a2 outprefix"""
import sympy as sp, json, sys
t = sp.Symbol('t')
r, d, dl, c = int(sys.argv[1]), int(sys.argv[2]), sp.Rational(sys.argv[3]), 1
a1, a2 = sp.Rational(sys.argv[4]), sp.Rational(sys.argv[5])
out = sys.argv[6]
wc = {r: sp.Integer(1)}
for m in range(r, d):
    wc[m + 1] = wc[m] * (m - d) * (m + d - r - dl) / (c * (m + 1) * (m - r + 1))
w = sp.expand(sum(wc[m] * t**m for m in wc)); g = sp.expand(t * sp.diff(w, t) - r * w)
J = lambda p: sp.integrate(p, (t, 0, t)); D = sp.diff
Qg = [w, g, J(w), J(g), t * w, t * g]
b1, b2 = sp.symbols('b1 b2'); qs = sp.symbols('q0:6')
whp = D(g, t, 2) + b1 * D(w, t) + b2 * D(g, t)
eqs = sp.Poly(sp.expand((t - c) * whp - sum(q * p for q, p in zip(qs, Qg))), t).all_coeffs()
sol = sp.solve(eqs, [b1, b2] + list(qs), dict=True)
print('solutions', sol)
s = sol[0]; s = {k: v.subs({q: 0 for q in qs if q not in s}) for k, v in s.items()}
whp = sp.expand(whp.subs(s).subs({q: 0 for q in qs}))
wh = sp.expand(D(w, t, 2) + a1 * D(w, t) + a2 * D(g, t))
W = [w, g, D(w, t), D(g, t), wh, whp]
for p in W: assert sp.expand(p).subs(t, 0) == 0, 'element of W does not vanish at 0'
rows = [[sp.Poly(p, t).coeff_monomial(t**k) for k in range(1, d + 1)] for p in W]
assert all(sp.Poly(p, t).degree() <= d for p in W)
print('w =', w); print('g =', g); print("w_h' =", whp)
M = sp.Matrix(rows); print('rank W', M.rank())
rowsI = []
for row in rows:
    L = sp.ilcm(*[sp.fraction(x)[1] for x in row]); rowsI.append([int(x * L) for x in row])
    assert all(x * L == int(x * L) for x in row)
json.dump(rowsI, open(out + '.json', 'w'))
Urows = []
for p in (w, g):
    cs = [sp.Poly(p, t).coeff_monomial(t**k) for k in range(1, d + 1)]
    L = sp.ilcm(*[sp.fraction(x)[1] for x in cs]); Urows.append([int(x * L) for x in cs])
json.dump(Urows, open(out + '_U.json', 'w'))
print('saved', out)
