"""Check A: the tower algebra arithmetic of rings.py (build_tower, AlgebraRing) against evaluation at every complex
point of the tower (numerically, 50 digits): for random elements a, b, phi(a*b) = phi(a) phi(b), phi(a+b) = ..., and
a * inv(a) = 1 exactly. Towers: (u^2 - 2, v^2 - u v - 1), (k^3 - 4/5 k^2 - 87/125 k + 1314/125, r^2 - (k^2 + 1/3) r - 5),
and a three-level tower (u^2 - 3, v^3 - u v - 1, w^2 - v w - u)."""
import os
import random
import sys
from fractions import Fraction

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'tools', 'spancheck'))
from rings import build_tower, AlgebraRing, NotUnit  # noqa: E402
from tabio import parse_poly  # noqa: E402

mp.mp.dps = 50
TOWERS = [
    [('u', 'u^2 - 2'), ('v', 'v^2 - u*v - 1')],
    [('k', 'k^3 - 4/5*k^2 - 87/125*k + 1314/125'), ('r', 'r^2 - (k^2 + 1/3)*r - 5')],
    [('u', 'u^2 - 3'), ('v', 'v^3 - u*v - 1'), ('w', 'w^2 - v*w - u')],
]


def points(rels, names):
    pts = [()]
    for lvl, (nm, rel) in enumerate(rels):
        new = []
        for pt in pts:
            deg = max(e[lvl] for e in rel)
            co = [mp.mpc(0)] * (deg + 1)
            for e, c in rel.items():
                t = mp.mpf(c.numerator) / c.denominator
                for r, k in zip(pt, e[:lvl]):
                    t *= r ** k
                co[e[lvl]] += t
            for r in mp.polyroots(co[::-1], maxsteps=200, extraprec=200):
                new.append(pt + (r,))
        pts = new
    return pts


def main():
    rnd = random.Random(5)
    bad = 0
    for spec in TOWERS:
        names, rels = [], []
        for nm, txt in spec:
            names.append(nm)
            rels.append((nm, parse_poly(txt, names)))
        nv = len(names)
        D, tab, gens = build_tower(rels, nv)
        R = AlgebraRing(D, tab)
        ge = [R.from_vec(g) for g in gens]
        # basis monomials: index e1 + d1 e2 + ...
        degs = [max(e[l] for e in rel) for l, (_, rel) in enumerate(rels)]
        pts = points(rels, names)
        assert len(pts) == D, (len(pts), D)

        def phi(a, pt):
            # a = sum_i a_i e_i, e_i the monomial with exponents from the index
            nums, den = a
            acc = mp.mpc(0)
            for idx, x in enumerate(nums):
                if x:
                    rem, mono = idx, mp.mpc(1)
                    for r, d in zip(pt, degs):
                        mono *= r ** (rem % d)
                        rem //= d
                    acc += mp.mpf(x) / den * mono
            return acc
        # generators map to the coordinates
        for k, g in enumerate(ge):
            for pt in pts:
                if abs(phi(g, pt) - pt[k]) > mp.mpf(10) ** -40:
                    bad += 1
                    print('generator %s wrong at a point' % names[k])
        for _ in range(30):
            a = R.from_vec([Fraction(rnd.randint(-9, 9), rnd.randint(1, 5)) for _ in range(D)])
            b = R.from_vec([Fraction(rnd.randint(-9, 9), rnd.randint(1, 5)) for _ in range(D)])
            ab, apb = R.mul(a, b), R.add(a, b)
            for pt in pts:
                for lhs, rhs in ((phi(ab, pt), phi(a, pt) * phi(b, pt)), (phi(apb, pt), phi(a, pt) + phi(b, pt))):
                    if abs(lhs - rhs) > mp.mpf(10) ** -35 * (1 + abs(rhs)):
                        bad += 1
                        print('homomorphism fails', spec, lhs, rhs)
            try:
                ia = R.inv_or_split(a)
                if R.mul(a, ia) != R.one:
                    bad += 1
                    print('a * inv(a) != 1')
            except NotUnit:
                print('note: random element is a zero divisor in', spec)
            dd = R.dot([(a, b), (b, b), (a, a)])
            if dd != R.add(R.add(R.mul(a, b), R.mul(b, b)), R.mul(a, a)):
                bad += 1
                print('dot differs from sum of products')
        print('tower %s: D = %d, %d points checked' % ([t for _, t in spec], D, len(pts)))
    print('test_tower_ring: %d failures' % bad)
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
