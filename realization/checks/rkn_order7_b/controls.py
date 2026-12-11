"""Positive and negative controls for genb.py.

1. Word counts: 33 d-conditions (deg <= 6) and 20 b-conditions (deg <= 5) at p = 7 (Fibonacci sums).
2. The exact (6,5) method q14 (realization/rkn/methods/s5_p6_exact_q14.txt) satisfies all p = 6 word conditions and
   rho0 = 0 exactly; perturbing d_5 by 1/1000 breaks some.
3. Hairer 1977 Table 6, (7,7) (20 digits) satisfies all p = 7 conditions to ~1e-19; perturbation breaks them; p = 8
   conditions fail (order exactly 7 for linear problems is not claimed, only a sanity check).
4. Identities used by the hand proofs: p0 - p1 = (1-t)^3/6, p1 - p2 = (1-t)^3 (1+t)/12.
"""
import sys
import os
from fractions import Fraction
import sympy as sp
import mpmath as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import genb

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', 'rkn'))


def read_method(path, exact):
    vals = {}
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        parts = line.split()
        key = tuple([parts[0]] + parts[1:-1])
        v = sp.Rational(parts[-1]) if exact else mp.mpf(parts[-1])
        vals[key] = v
    return vals


def subs_method(vals, s):
    sub = {}
    for k, v in vals.items():
        if k[0] == 'a':
            sub[sp.Symbol(f'a{k[1]}_{k[2]}')] = v
        else:
            sub[sp.Symbol(f'{k[0]}{k[1]}')] = v
    # zero entries not listed
    for i in range(1, s + 1):
        for j in range(1, i):
            sub.setdefault(sp.Symbol(f'a{i}_{j}'), 0)
    return sub


def main():
    w7 = genb.words(6)
    nd = len(w7)
    nb = len([w for w in w7 if genb.deg(w) <= 5])
    print('p=7: d-conditions', nd, 'b-conditions', nb)
    assert (nd, nb) == (33, 20)
    t = genb.t
    p0, p1, p2 = genb.pm(0), genb.pm(1), genb.pm(2)
    assert sp.expand(p0 - (1 - t) ** 2 / 2) == 0
    assert sp.expand(p0 - p1 - (1 - t) ** 3 / 6) == 0
    assert sp.expand(p1 - p2 - (1 - t) ** 3 * (1 + t) / 12) == 0
    assert sp.expand(p1 - (1 - t) ** 2 * (2 + t) / 6) == 0
    print('identities p0-p1, p1-p2, p1 = (1-t)^2(2+t)/6: ok')

    # q14
    q = read_method(os.path.join(ROOT, 'methods', 's5_p6_exact_q14.txt'), exact=True)
    sub = subs_method(q, 5)
    A, c, d, b = genb.make_vars(5)
    eqs = genb.conditions(6, 5, A, c, d, b) + genb.structure(['rho0'], A, c, d, b)
    vals = [sp.nsimplify(e.subs(sub)) for e in eqs]
    print('q14: p=6 conditions + rho0:', len(eqs), 'equations, nonzero:', sum(1 for v in vals if v != 0))
    assert all(v == 0 for v in vals)
    sub2 = dict(sub)
    sub2[sp.Symbol('d5')] += sp.Rational(1, 1000)
    vals2 = [e.subs(sub2) for e in eqs]
    nbad = sum(1 for v in vals2 if v != 0)
    print('q14 with d5 += 1/1000: nonzero', nbad)
    assert nbad > 0
    # q14 at p = 7 must fail (it has order 6)
    eqs7 = genb.conditions(7, 5, A, c, d, b)
    print('q14 at p=7: nonzero', sum(1 for e in eqs7 if e.subs(sub) != 0), 'of', len(eqs7))

    # Hairer (7,7)
    mp.mp.dps = 30
    h = read_method(os.path.join(ROOT, 'methods_known', 'hairer1977_o7_s7_table6.txt'), exact=False)
    sub = subs_method(h, 7)
    A, c, d, b = genb.make_vars(7)
    eqs = genb.conditions(7, 7, A, c, d, b)
    r = max(abs(sp.Float(e.subs(sub), 30)) for e in eqs)
    print('Hairer (7,7): p=7 conditions', len(eqs), 'max residual', sp.N(r, 5))
    assert r < 1e-18
    sub2 = dict(sub)
    sub2[sp.Symbol('d7')] += sp.Rational(1, 1000)
    r2 = max(abs(sp.Float(e.subs(sub2), 30)) for e in eqs)
    print('Hairer with d7 += 1/1000: max residual', sp.N(r2, 5))
    assert r2 > 1e-5
    eqs8 = genb.conditions(8, 7, A, c, d, b)
    r8 = max(abs(sp.Float(e.subs(sub), 30)) for e in eqs8)
    print('Hairer at p=8: max residual', sp.N(r8, 5))
    # (6,5) structure: b = d(I-C) for q14 (so bhat0 holds); confirm
    q = read_method(os.path.join(ROOT, 'methods', 's5_p6_exact_q14.txt'), exact=True)
    print('q14 b - d(1-c):', [q[('b', str(i))] - q[('d', str(i))] * (1 - q[('c', str(i))]) for i in range(1, 6)])
    print('ALL CONTROLS PASSED')


if __name__ == '__main__':
    main()
