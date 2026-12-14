#!/usr/bin/env python3
"""Positive controls for the local bound nu(disc Phi) >= 2 (h_1 + ... + h_5) (claim 1).

Valuation: the p-adic valuation on Q (any discrete valuation will do for the statement).  Random sextics with
prescribed coefficient valuations; exact binary discriminant (homogeneous of degree 10, root at infinity allowed);
compare.  Includes cases with zero roots (a_0 = 0, a_0 = a_1 = 0), a root at infinity (a_6 = 0), both
(a_0 = a_6 = 0), and polynomials whose discriminant valuation is known in closed form.
"""
import random
import sys
import os
from fractions import Fraction
import sympy as sp

sys.path.insert(0, os.path.dirname(__file__))
from hull_table import lower_hull_heights

c, d = sp.symbols('c d')


def nu(x, p):
    x = sp.Rational(x)
    if x == 0:
        return None
    n, m = x.p, x.q
    v = 0
    while n % p == 0:
        n //= p; v += 1
    while m % p == 0:
        m //= p; v -= 1
    return v


def bin_disc(a):
    """Binary sextic discriminant up to sign: Res_{5,5}(F_c, F_d) / 6^4 (Sylvester; Res(F_c,F_d) = +-n^(n-2) Disc)."""
    F = sum(sp.Integer(a[i]) * c**i * d**(6 - i) for i in range(7))
    Fc = sp.expand(sp.diff(F, c)).subs(d, 1)
    Fd = sp.expand(sp.diff(F, d)).subs(d, 1)
    b = [sp.Poly(Fc, c).coeff_monomial(c**l) for l in range(6)]
    e = [sp.Poly(Fd, c).coeff_monomial(c**l) for l in range(6)]
    M = sp.zeros(10, 10)
    for r in range(5):
        for l in range(6):
            M[r, r + l] = b[5 - l]
            M[r + 5, r + l] = e[5 - l]
    return M.det() / 6**4


def bound(a, p):
    vals = [nu(x, p) for x in a]
    h = lower_hull_heights(vals)
    if any(h[i] is None for i in range(1, 6)):
        return None  # +infinity
    return 2 * sum(h[1:6])


def run(p, trials, rng):
    stats = dict(n=0, eq=0, lt=0)
    for t in range(trials):
        kind = t % 6
        vals = [rng.randint(0, 5) for _ in range(7)]
        a = [rng.choice([1, 2, -1, 4, 5, 7, -2]) * p**vals[i] for i in range(7)]
        a = [x + rng.randint(0, 3) * p**(vals[i] + 1) for i, x in enumerate(a)]
        if kind == 1:
            a[0] = 0
        elif kind == 2:
            a[0] = a[1] = 0
        elif kind == 3:
            a[6] = 0
        elif kind == 4:
            a[0] = a[6] = 0
        D = bin_disc(a)
        B = bound(a, p)
        nD = nu(D, p)
        ok = (B is None and nD is None) or (B is not None and (nD is None or nD >= B))
        assert ok, (a, B, nD)
        stats['n'] += 1
        if B is not None and nD is not None:
            if nD == B:
                stats['eq'] += 1
            else:
                stats['lt'] += 1
    return stats


def known_answers():
    # Phi = prod (c - p^{e_j} u_j) with units u_j distinct mod p: nu(disc) = 2 sum_{i<j} min(e_i, e_j) exactly.
    p = 7
    for es in ([0, 1, 2, 3, 4, 5], [0, 0, 1, 1, 3, 3], [2, 2, 2, 2, 2, 2], [0, 1, 1, 1, 2, 7]):
        us = [1, 2, 3, 4, 5, 6]
        roots = [sp.Integer(p)**e * u for e, u in zip(es, us)]
        poly = sp.Poly(sp.prod([c - r for r in roots]), c)
        a = [poly.coeff_monomial(c**i) for i in range(7)]
        exact = 2 * sum(min(es[i], es[j]) for i in range(6) for j in range(i + 1, 6))
        # roots with equal valuation and units distinct mod p: differences have exactly that valuation
        D = bin_disc(a)
        B = bound(a, p)
        print(f"  roots of valuations {es}: nu(disc) = {nu(D, p)}, expected {exact}, hull bound {B}")
        assert nu(D, p) == exact and B == exact
    # a case where the bound is strict: two roots with the same valuation and the same unit mod p
    roots = [1, 1 + 5**3, 2, 3, 4, 6]
    poly = sp.Poly(sp.prod([c - r for r in roots]), c)
    a = [poly.coeff_monomial(c**i) for i in range(7)]
    print(f"  roots 1, 1+5^3, 2, 3, 4, 6: nu(disc) = {nu(bin_disc(a), 5)}, hull bound {bound(a, 5)} (strict, as expected)")
    assert nu(bin_disc(a), 5) == 10 and bound(a, 5) == 0  # pairs (1,1+5^3), (1,6), (6,1+5^3): 2(3+1+1)


if __name__ == '__main__':
    rng = random.Random(14122026)
    print("known answers (p = 7; last case p = 5):")
    known_answers()
    for p in (2, 3, 7):
        s = run(p, 240, rng)
        print(f"p = {p}: {s['n']} random sextics (kinds: generic, a0=0, a0=a1=0, a6=0, a0=a6=0, generic), "
              f"bound <= nu(disc) in all; equality {s['eq']}, strict {s['lt']} (finite cases)")
