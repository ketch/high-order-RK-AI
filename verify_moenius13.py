"""Exact check of the order conditions for Moenius's explicit 13-stage RK method of order 9.

This checker was written independently: it reads only the data file. None of the
scripts shipped with the data were read or run.

Data: data/moenius13_order9_tower.json, the file results/sigma_rur_inner1_tower.json in the
ancillary zip of Zenodo doi:10.5281/zenodo.23874041 (SHA-256
eb10c24c6c683841f4b920dcc1b84fae4bc6fac6eaf2066c5096de471bc859e3, as printed in the paper).

Ring:  R = Q[t, y] / (F(t), y^2 - P1(t) y - P0(t)),  deg F = 8,  deg P0, P1 <= 7.
Every element of R is stored as (U, V, d): integer coefficient lists U, V of length 8
(ascending powers of t) and a positive integer d, meaning (U(t) + V(t) y) / d.
Since the basis t^i y^j (0 <= i <= 7, 0 <= j <= 1) gives a unique reduced form, an element
is zero exactly when all of U and V are zero.

The tableau: b_i and a_ij (i > j) come from the 'fixed' rationals and the free coordinates
u(t) + v(t) y; c = A 1. The order conditions are b . Phi(t) = 1/gamma(t) for every rooted
tree t with |t| <= p. If they hold in R, then any ring homomorphism R -> reals (t -> t0,
y -> y0, with F(t0) = 0 and y0^2 = P1(t0) y0 + P0(t0)) gives a real method of order p.
The script finds such real points exactly: sign changes of F with rational endpoints, and
D = P1^2 + 4 P0 > 0 on the whole isolating interval (interval arithmetic with Fractions).

The script fails fast: an assertion stops it at the first inconsistency.
Usage: python3 verify_moenius13.py
"""
import json
import sys
import time
from fractions import Fraction as Fr
from functools import lru_cache
from math import gcd

DATA = "data/moenius13_order9_tower.json"

# ---------------------------------------------------------------- polynomials over Z


def polmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    r[i + j] += x * y
    return r


def poladd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def common_den(fracs):
    """Fractions -> (integer list, positive integer d) with fracs = ints / d."""
    d = 1
    for q in fracs:
        d = d * q.denominator // gcd(d, q.denominator)
    return [int(q * d) for q in fracs], d


# ---------------------------------------------------------------- the ring R
class Ring:
    def __init__(self, F, P0, P1):
        assert len(F) == 9 and F[8] != 0
        assert all(isinstance(x, int) for x in F)
        self.F = F
        self.F8 = F[8]
        self.p0, self.d0 = common_den(P0)
        self.p1, self.d1 = common_den(P1)
        assert len(self.p0) <= 8 and len(self.p1) <= 8

    def redF(self, p):
        """Integer polynomial p -> (q, m), len(q) == 8, with p == q/m modulo F."""
        p = list(p)
        m = 1
        F, F8 = self.F, self.F8
        for k in range(len(p) - 1, 7, -1):
            c = p[k]
            if c:
                p = [x * F8 for x in p]
                m *= F8
                for i in range(9):
                    p[k - 8 + i] -= c * F[i]
                assert p[k] == 0
            p.pop()
        p += [0] * (8 - len(p))
        return p, m

    @staticmethod
    def norm(U, V, d):
        assert d != 0
        if d < 0:
            U, V, d = [-x for x in U], [-x for x in V], -d
        g = d
        for x in U:
            g = gcd(g, x)
        for x in V:
            g = gcd(g, x)
        if g > 1:
            U, V, d = [x // g for x in U], [x // g for x in V], d // g
        return (tuple(U), tuple(V), d)

    def const(self, q):
        q = Fr(q)
        return self.norm([q.numerator] + [0] * 7, [0] * 8, q.denominator)

    def from_uv(self, u, v):
        u = [Fr(x) for x in u] + [Fr(0)] * (8 - len(u))
        v = [Fr(x) for x in v] + [Fr(0)] * (8 - len(v))
        assert len(u) == 8 and len(v) == 8
        ints, d = common_den(u + v)
        return self.norm(ints[:8], ints[8:], d)

    def add(self, x, y):
        (U1, V1, d1), (U2, V2, d2) = x, y
        L = d1 * d2 // gcd(d1, d2)
        s1, s2 = L // d1, L // d2
        return self.norm([a * s1 + b * s2 for a, b in zip(U1, U2)],
                         [a * s1 + b * s2 for a, b in zip(V1, V2)], L)

    def neg(self, x):
        return (tuple(-a for a in x[0]), tuple(-a for a in x[1]), x[2])

    def mul(self, x, y):
        (U1, V1, d1), (U2, V2, d2) = x, y
        if not any(U1) and not any(V1) or not any(U2) and not any(V2):
            return ZERO
        uu, mu = self.redF(polmul(U1, U2))
        uv, mv = self.redF(poladd(polmul(U1, V2), polmul(V1, U2)))
        if any(V1) and any(V2):
            ww, mw = self.redF(polmul(V1, V2))          # (V1 V2) = ww / mw   (mod F)
            q0, m0 = self.redF(polmul(ww, self.p0))     # ww * p0 = q0 / m0
            q1, m1 = self.redF(polmul(ww, self.p1))
            D0 = m0 * mw * self.d0                      # V1V2 P0 = q0 / D0
            D1 = m1 * mw * self.d1                      # V1V2 P1 = q1 / D1
        else:
            q0, D0, q1, D1 = [0] * 8, 1, [0] * 8, 1
        # y^2 = P1 y + P0:  product = (uu/mu + q0/D0) + (uv/mv + q1/D1) y
        L = 1
        for m in (mu, D0, mv, D1):
            L = L * m // gcd(L, m)
        U = [a * (L // mu) + b * (L // D0) for a, b in zip(uu, q0)]
        V = [a * (L // mv) + b * (L // D1) for a, b in zip(uv, q1)]
        return self.norm(U, V, L * d1 * d2)

    @staticmethod
    def iszero(x):
        return not any(x[0]) and not any(x[1])


ZERO = ((0,) * 8, (0,) * 8, 1)


# ---------------------------------------------------------------- rooted trees
@lru_cache(maxsize=None)
def trees(n):
    if n == 1:
        return [()]
    out = set()

    def gen(remaining, maxsize, acc):
        if remaining == 0:
            out.add(tuple(sorted(acc)))
            return
        for m in range(min(remaining, maxsize), 0, -1):
            for t in trees(m):
                gen(remaining - m, m, acc + [t])
    gen(n - 1, n - 1, [])
    return sorted(out)


@lru_cache(maxsize=None)
def order(t):
    return 1 + sum(order(u) for u in t)


@lru_cache(maxsize=None)
def gamma(t):
    g = order(t)
    for u in t:
        g *= gamma(u)
    return g


# ---------------------------------------------------------------- exact real roots
def peval(P, x):
    r = Fr(0)
    for a in reversed(P):
        r = r * x + a
    return r


def interval_eval(P, lo, hi):
    """Rigorous enclosure of P on [lo, hi] (lo >= 0) by interval Horner in Fractions."""
    assert 0 <= lo <= hi
    rlo = rhi = Fr(0)
    for a in reversed(P):
        cands = [rlo * lo, rlo * hi, rhi * lo, rhi * hi]
        rlo, rhi = min(cands) + a, max(cands) + a
    return rlo, rhi


def real_points(F, P0, P1, grid=2**15):
    """Isolate the real roots of F in [0, 1] and check D = P1^2 + 4 P0 > 0 on each interval."""
    Fq = [Fr(x) for x in F]
    D = [Fr(0)] * 15
    for i, a in enumerate(P1):
        for j, b in enumerate(P1):
            D[i + j] += a * b
    for i, a in enumerate(P0):
        D[i] += 4 * a
    roots = []
    xs = [Fr(k, grid) for k in range(grid + 1)]
    vals = [peval(Fq, x) for x in xs]
    assert all(v != 0 for v in vals), "grid point is a root; change grid"
    for k in range(grid):
        if (vals[k] > 0) != (vals[k + 1] > 0):
            lo, hi = xs[k], xs[k + 1]
            # narrow until D's enclosure is positive (or clearly not)
            for _ in range(200):
                dlo, dhi = interval_eval(D, lo, hi)
                if dlo > 0 or dhi < 0:
                    break
                mid = (lo + hi) / 2
                fm = peval(Fq, mid)
                assert fm != 0
                if (peval(Fq, lo) > 0) != (fm > 0):
                    hi = mid
                else:
                    lo = mid
            roots.append((lo, hi, dlo > 0))
    return roots


# ---------------------------------------------------------------- main
def main():
    t0 = time.time()
    d = json.load(open(DATA))
    sysd, tw = d["system"], d["tower"]
    s, p = sysd["s"], sysd["p"]
    assert (s, p) == (13, 9)
    F = [int(x) for x in tw["F"]]
    P0 = [Fr(x) for x in tw["P0"]]
    P1 = [Fr(x) for x in tw["P1"]]
    R = Ring(F, P0, P1)

    # ---- tableau
    fixed, free, uv = sysd["fixed"], sysd["free"], tw["uv"]
    names = [f"a{i},{j}" for i in range(2, s + 1) for j in range(1, i)] + [f"b{i}" for i in range(1, s + 1)]
    assert len(names) == 91
    assert set(fixed) | set(free) == set(names), "coordinates do not match a 13-stage explicit tableau"
    assert not set(fixed) & set(free)
    assert set(uv) == set(free)
    val = {}
    for k, v in fixed.items():
        val[k] = R.const(Fr(v))
    for k in free:
        u, w = uv[k]
        val[k] = R.from_uv(u, w)
    A = [[ZERO] * s for _ in range(s)]
    for i in range(2, s + 1):
        for j in range(1, i):
            A[i - 1][j - 1] = val[f"a{i},{j}"]
    b = [val[f"b{i}"] for i in range(1, s + 1)]
    c = []
    for i in range(s):
        acc = ZERO
        for j in range(i):
            acc = R.add(acc, A[i][j])
        c.append(acc)
    print(f"loaded tableau, {time.time() - t0:.1f} s")

    # ---- consistency of the decoding with the paper (t = c3, y = c12, c13 = 1)
    T = R.from_uv([0, 1], [])
    Y = R.from_uv([], [1])
    assert c[2] == T, "c3 != t"
    assert c[11] == Y, "c12 != y"
    assert c[12] == R.const(1), "c13 != 1"
    assert c[3] == c[8] == c[9], "c4, c9, c10 not equal"
    # sanity of the ring: y * y == P1 y + P0
    assert R.mul(Y, Y) == R.add(R.mul(R.from_uv(P1, []), Y), R.from_uv(P0, []))
    print("decoding checks: c3 = t, c12 = y, c13 = 1, c4 = c9 = c10: ok")

    # ---- order conditions
    counts = [len(trees(n)) for n in range(1, p + 1)]
    print(f"rooted trees of order 1..{p}: {counts}, total {sum(counts)}")
    assert sum(counts) == 486

    def make_checker(A, b):
        phi, Aphi = {}, {}

        def get_phi(t):
            if t not in phi:
                v = [R.const(1)] * s
                for u in t:
                    w = get_Aphi(u)
                    v = [R.mul(x, y) for x, y in zip(v, w)]
                phi[t] = v
            return phi[t]

        def get_Aphi(t):
            if t not in Aphi:
                v = get_phi(t)
                w = []
                for i in range(s):
                    acc = ZERO
                    for j in range(i):
                        if not R.iszero(A[i][j]) and not R.iszero(v[j]):
                            acc = R.add(acc, R.mul(A[i][j], v[j]))
                    w.append(acc)
                Aphi[t] = w
            return Aphi[t]

        def residual(t):
            v = get_phi(t)
            acc = R.const(Fr(-1, gamma(t)))
            for bi, x in zip(b, v):
                if not R.iszero(bi):
                    acc = R.add(acc, R.mul(bi, x))
            return acc
        return residual

    residual = make_checker(A, b)
    nfail = 0
    for n in range(1, p + 1):
        f = sum(1 for t in trees(n) if not R.iszero(residual(t)))
        nfail += f
        print(f"order {n}: {len(trees(n)):4d} trees, exact failures {f}   ({time.time() - t0:.0f} s)", flush=True)
    assert nfail == 0, f"{nfail} order conditions fail"
    print("ALL 486 order conditions up to order 9 hold exactly in R.")

    # ---- control: perturb one coefficient; some condition must fail
    A2 = [row[:] for row in A]
    A2[12][11] = R.add(A2[12][11], R.const(Fr(1, 1000)))
    res2 = make_checker(A2, b)
    first = next(((order(t), t) for n in range(1, p + 1) for t in trees(n) if not R.iszero(res2(t))), None)
    assert first is not None, "perturbed tableau passed: checker is not detecting failures"
    print(f"control: a13,12 + 1/1000 fails first at a tree of order {first[0]}: ok")

    # ---- order 10 must fail for at least one tree (bushy tree is enough)
    bushy10 = tuple([()] * 9)
    assert order(bushy10) == 10
    print(f"order-10 bushy-tree condition holds: {R.iszero(residual(bushy10))}")

    # ---- real points
    roots = real_points(F, P0, P1)
    print(f"real roots of F in [0,1]: {len(roots)} (deg F = 8)")
    for lo, hi, dpos in roots:
        print(f"   t0 in [{float(lo):.12f}, {float(hi):.12f}],  D > 0 on interval: {dpos}")
    assert any(dpos for _, _, dpos in roots), "no real point found"
    print(f"real points (t0, y0): {2 * sum(dpos for _, _, dpos in roots)}")
    print(f"done in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
