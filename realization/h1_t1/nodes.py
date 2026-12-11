"""nodes.py: exact special nodes of a space W: the lam with L_lam != 0, i.e. rank(JW + (t - lam)W) < dim W1.
usage: python3 -B nodes.py WFILE"""
import sys, json, random
import sympy as sp
lam, t = sp.symbols('lam t')
rows = json.load(open(sys.argv[1]))
W = [sum(sp.Rational(a) * t**(k + 1) for k, a in enumerate(r)) for r in rows]
J = lambda p: sp.integrate(p, (t, 0, t))
D = max(len(r) for r in rows) + 1
vec = lambda p: [sp.Poly(p, t).coeff_monomial(t**k) for k in range(1, D + 1)]
W1 = sp.Matrix([vec(p) for p in W] + [vec(J(p)) for p in W] + [vec(t * p) for p in W])
m = W1.rank(); print('dim W1', m)
M = sp.Matrix([vec(J(p)) for p in W] + [vec(sp.expand((t - lam) * p)) for p in W])
random.seed(1)
dets = []
for k in range(2):
    Pm = sp.Matrix(m, M.rows, lambda i, j: random.randint(-9, 9))
    # coordinates in a basis of W1: project with a random full-rank map on the column side
    Qm = sp.Matrix(M.cols, m, lambda i, j: random.randint(-9, 9))
    dets.append(sp.expand((Pm * M * Qm).det()))
G = sp.gcd(dets[0], dets[1])
print('gcd of two random m x m determinants:', sp.factor(G))
for f, e in sp.factor_list(G)[1]:
    for rt in sp.roots(sp.Poly(f, lam)) if sp.degree(f, lam) <= 2 else [None]:
        if rt is None: print('factor', f); continue
        print('root', rt, 'dim L =', m - M.subs(lam, rt).rank())
