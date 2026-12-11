"""cand_x1.py: x' = 1 analog of cand_c.py: case K2 with alpha + mu (gamma - 1) = 0, i.e.
u_m / u_(m-1) = (m - d - 1)(m + d - r - 1) / (mu m (m - r)), W = <u, u', tu', (tu')', s2>,
s2 = q / (t - lam), q in Q_1(u), q(lam) = 0 (lam = 0: q / t).
usage: python3 -B cand_x1.py r d lam mu outprefix [seed]"""
import sys, json, random
import sympy as sp
t = sp.Symbol('t')
r, d = int(sys.argv[1]), int(sys.argv[2]); lam = sp.Rational(sys.argv[3]); mu = sp.Rational(sys.argv[4]); out = sys.argv[5]
random.seed(int(sys.argv[6]) if len(sys.argv) > 6 else 1)
uc = {r: sp.Integer(1)}
for m in range(r + 1, d + 1): uc[m] = uc[m - 1] * (m - d - 1) * (m + d - r - 1) / (mu * m * (m - r))
u = sp.expand(sum(uc[m] * t**m for m in uc))
D = lambda p: sp.expand(sp.diff(p, t)); J = lambda p: sp.expand(sp.integrate(p, (t, 0, t)))
Qg = [u, J(u), t * u]
xs = sp.symbols('x0:3'); q = sum(x * p for x, p in zip(xs, Qg))
if lam != 0: q = q.subs(xs[0], sp.solve(q.subs(t, lam), xs[0])[0])
q = sp.expand(q.subs({x: random.randint(-5, 5) for x in xs}))
s2 = sp.expand(sp.cancel(q / (t - lam)))
W = [u, D(u), t * D(u), D(t * D(u)), s2]
for p in W: assert p.subs(t, 0) == 0 and sp.Poly(p, t).degree() <= d
rows = []
for p in W:
    cs = [sp.Poly(p, t).coeff_monomial(t**k) for k in range(1, d + 1)]
    L = sp.ilcm(*[sp.fraction(x)[1] for x in cs]); rows.append([int(x * L) for x in cs])
json.dump(rows, open(out + '.json', 'w')); json.dump(rows[:1], open(out + '_U.json', 'w'))
print('u =', u); print('rank W', sp.Matrix(rows).rank(), 'saved', out)
