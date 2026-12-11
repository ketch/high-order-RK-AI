import sympy as sp, json, sys
t = sp.Symbol('t')
rows = json.load(open(sys.argv[1])); Ur = json.load(open(sys.argv[2]))
P = lambda r: sum(sp.Rational(a) * t**(k + 1) for k, a in enumerate(r))
W = [P(r) for r in rows]; U = [P(r) for r in Ur]
J = lambda p: sp.integrate(p, (t, 0, t))
vec = lambda p: [sp.Poly(p, t).coeff_monomial(t**k) for k in range(1, 11)]
rk = lambda L: sp.Matrix([vec(p) for p in L]).rank()
Q = U + [J(u) for u in U] + [t * u for u in U]
print('dim W', rk(W), 'dim Q', rk(Q), 'dim W+Q', rk(W + Q), '(want x + x\' + 2 - x\' = 8)')
wh = W[4]
print('t*w_h in W+Q?', rk(W + Q + [t * wh]) == rk(W + Q))
print('dim W+Q+JW+tW', rk(W + Q + [J(p) for p in W] + [t * p for p in W]))
