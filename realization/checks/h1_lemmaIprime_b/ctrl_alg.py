"""Positive control for algebraic nodes: chain spaces at conjugate algebraic nodes (roots of an irreducible
quadratic or cubic), built over Q from the coordinates of the functionals in a power basis.
usage: python3 -B ctrl_alg.py
"""
import random, sympy as sp
from fractions import Fraction as Fr
from math import factorial
import xclos

c = sp.Symbol('c')

def I_sym(j, xi, k):
    return [sp.Rational(factorial(n), factorial(n + j)) * xi ** (n + j) if n + j >= 0 else 0 for n in range(1, k + 1)]

def rational_rows(funcs, F):
    """split functionals with entries in Q[theta]/(F) into rational rows (coefficients of theta^j)"""
    d = sp.degree(F, c); rows = []
    for f in funcs:
        parts = [[Fr(0)] * len(f) for _ in range(d)]
        for i, e in enumerate(f):
            r = sp.Poly(sp.rem(sp.expand(e), F, c), c)
            for (pw,), co in r.terms():
                q = sp.Rational(co); parts[pw][i] = Fr(int(q.p), int(q.q))
        rows += parts
    return rows

def space(k, F, chains, rational_chains=()):
    """chains: list of (j0, L) at the root theta of F (all conjugates come in automatically)"""
    funcs = [I_sym(j, c, k) for j0, L in chains for j in range(j0, j0 + L + 1)]
    rows = rational_rows(funcs, F)
    for xi, j0, L in rational_chains:
        for j in range(j0, j0 + L + 1):
            rows.append([Fr(int(sp.Rational(v).p), int(sp.Rational(v).q)) for v in I_sym(j, sp.Integer(xi), k)])
    N = xclos.kernel(rows, k)
    return [list(v) + [Fr(0)] for v in N]

if __name__ == '__main__':
    rng = random.Random(5)
    cases = [
        ('rational analog k=6 nodes 3,7 (sharp6)', 6, (c - 3) * (c - 7), None),
        ('k=6, chains (2,0) at roots of c^2-10c+21 -> rational, as sharp6', 6, c**2 - 10 * c + 21, [(2, 0)]),
        ('k=6, chains (2,0) at roots of c^2-2', 6, c**2 - 2, [(2, 0)]),
        ('k=8, chains (2,1) at roots of c^2-2', 8, c**2 - 2, [(2, 1)]),
        ('k=8, chains (2,1) at roots of c^2-c-1', 8, c**2 - c - 1, [(2, 1)]),
        ('k=9, chains (2,0) at roots of c^3-3c-1', 9, c**3 - 3 * c - 1, [(2, 0)]),
        ('k=8, chain (2,1) at roots of c^2-2 plus a rational chain', 9, c**2 - 2, [(2, 1)]),
    ]
    for name, k, F, ch in cases:
        if ch is None: continue
        W = space(k, F, ch, rational_chains=((5, 2, 1),) if 'plus' in name else ())
        if not W: print(name, 'empty'); continue
        out, S, Sb = xclos.analyze(W, rng)
        print('%s: x=%d b=%d mono=%d levels=%s closure=%d/%d rkW=%d H=%s' % (name, out['x'], out['b'], out['mono'], out['dims'],
              out['closure'], out['x'] + out['b'], out['rkW'], out.get('H')))
        for lev, nd in enumerate(out['nodes']):
            print('    step %d: %s' % (lev + 1, nd))
