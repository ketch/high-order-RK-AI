"""cand_c.py: x' = 2, normal form X1 with delta = 1, subcase (c): W = U + DQ + <s1, s2>,
s1 = g'' + a1 w' + a2 g' (a1 = alpha / c makes C h1 = c h1), s2 = q / (t - lam), q in Q_1(U), q(lam) = 0.
usage: python3 -B cand_c.py r d lam c outprefix [seed]   (exact over Q; writes JSON rows of t^1..t^d)"""
import sys, json
import sympy as sp
t = sp.Symbol('t')
r, d = int(sys.argv[1]), int(sys.argv[2]); lam = sp.Rational(sys.argv[3]); c = sp.Rational(sys.argv[4]); out = sys.argv[5]
dl = 1
wc = {r: sp.Integer(1)}
for m in range(r, d): wc[m + 1] = wc[m] * (m - d) * (m + d - r - dl) / (c * (m + 1) * (m - r + 1))
w = sp.expand(sum(wc[m] * t**m for m in wc)); g = sp.expand(t * sp.diff(w, t) - r * w)
D = lambda p: sp.expand(sp.diff(p, t)); J = lambda p: sp.expand(sp.integrate(p, (t, 0, t)))
# check (t - c) g' = gamma w + delta g
al, be = sp.symbols('al be')
sol = sp.solve(sp.Poly(sp.expand((t - c) * D(g) - al * w - be * g), t).all_coeffs(), [al, be], dict=True)
print('(t-c) g\' = al w + be g:', sol)
alpha = sol[0][al]
s1 = sp.expand(D(D(g)) + (alpha / c) * D(w))
Qg = [w, g, J(w), J(g), t * w, t * g]
xs = sp.symbols('x0:6')
q = sum(x * p for x, p in zip(xs, Qg))
# q(lam) = 0 and q not in (t - lam) U: take a generic solution
qv = sp.expand(q.subs(xs[0], sp.solve(q.subs(t, lam), xs[0])[0])) if lam != 0 else q
import random; random.seed(int(sys.argv[6]) if len(sys.argv) > 6 else int(lam * 7 + r + d))
qv = sp.expand(qv.subs({x: random.randint(-5, 5) for x in (xs[1:] if lam != 0 else xs)}))
s2 = sp.cancel(qv / (t - lam)); assert sp.Poly(s2, t).is_polynomial if hasattr(sp.Poly(s2, t), 'is_polynomial') else True
s2 = sp.expand(s2)
W = [w, g, D(w), D(g), s1, s2]
for p in W: assert p.subs(t, 0) == 0, 'not vanishing at 0'; assert sp.Poly(p, t).degree() <= d
rows = []
for p in W:
    cs = [sp.Poly(p, t).coeff_monomial(t**k) for k in range(1, d + 1)]
    L = sp.ilcm(*[sp.fraction(x)[1] for x in cs]); rows.append([int(x * L) for x in cs])
json.dump(rows, open(out + '.json', 'w')); json.dump(rows[:2], open(out + '_U.json', 'w'))
print('rank W', sp.Matrix(rows).rank(), ' saved', out)
