import sympy as sp, json
t = sp.Symbol('t')
rows = json.load(open('ex/cand1.json')); Ur = json.load(open('ex/cand1_U.json'))
P = lambda r: sum(sp.Rational(a) * t**(k + 1) for k, a in enumerate(r))
W = [P(r) for r in rows]; w, g = [P(r) for r in Ur]
J = lambda p: sp.integrate(p, (t, 0, t)); D = lambda p: sp.diff(p, t)
vec = lambda p: sp.Matrix([sp.Poly(sp.expand(p), t).coeff_monomial(t**k) for k in range(1, 10)])
Q = [w, g, J(w), J(g), t * w, t * g]
inQ = lambda p: sp.Matrix.hstack(*[vec(q) for q in Q]).rank() == sp.Matrix.hstack(*([vec(q) for q in Q] + [vec(p)])).rank()
wh, whp = W[4], W[5]
print('(t-1) w_h\' in Q:', inQ((t - 1) * whp))
print('t w\' in Q:', inQ(t * D(w)), '  (t-1) g\' in Q:', inQ((t - 1) * D(g)))
print('J w_h - w\' in Q:', inQ(J(wh) - D(w)), '  J w_h\' - g\' in Q:', inQ(J(whp) - D(g)))
