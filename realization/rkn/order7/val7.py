"""Validate gen7.py on exact methods: every generated polynomial must vanish at a method that has the order and the
structure assumed, and a perturbed method must violate some polynomial.

Usage: python3 val7.py METHODFILE p OPTIONS
(method file layout: lines 'a i j value', 'c i value', 'd i value', 'b i value'; '#' comments)
Node options (R.., c..=..) are not applied here: the method's own nodes are substituted, so use only
bhat0, rho0, FF, TF, ROWS.
"""
import sys
from fractions import Fraction
import sympy as sp
from gen7 import build


def load(fn):
    a, c, d, b = {}, {}, {}, {}
    for line in open(fn):
        t = line.split()
        if not t or t[0].startswith('#'):
            continue
        if t[0] == 'a':
            a[(int(t[1]), int(t[2]))] = Fraction(t[3])
        elif t[0] in 'cdb':
            {'c': c, 'd': d, 'b': b}[t[0]][int(t[1])] = Fraction(t[2])
    n = max(max(c), max(d))
    return n, a, c, d, b


def subsdict(n, a, c, d, b):
    S = {}
    for i in range(1, n + 1):
        for j in range(1, i):
            S[sp.Symbol(f'a{i}_{j}')] = sp.Rational(a.get((i, j), 0))
        S[sp.Symbol(f'c{i}')] = sp.Rational(c.get(i, 0))
        S[sp.Symbol(f'd{i}')] = sp.Rational(d.get(i, 0))
        S[sp.Symbol(f'b{i}')] = sp.Rational(b.get(i, 0))
    return S


if __name__ == '__main__':
    fn, p, opts = sys.argv[1], int(sys.argv[2]), sys.argv[3] if len(sys.argv) > 3 else ''
    n, a, c, d, b = load(fn)
    vars_, ps = build(p, n, opts)
    S = subsdict(n, a, c, d, b)
    vals = [P.as_expr().subs(S) for P in ps]
    nz = sum(1 for v in vals if v != 0)
    print(f'{fn.split("/")[-1]} p={p} n={n} opts={opts}: {len(ps)} polynomials, {nz} nonzero at the method')
    # perturbation: change the last weight d_n by 1/1000
    d2 = dict(d)
    d2[n] = d2.get(n, 0) + Fraction(1, 1000)
    S2 = subsdict(n, a, c, d2, b)
    nz2 = sum(1 for P in ps if P.as_expr().subs(S2) != 0)
    print(f'   perturbed d_{n} += 1/1000: {nz2} nonzero')
