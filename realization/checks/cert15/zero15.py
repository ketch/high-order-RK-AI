"""The 20 equations (A)-(D) of cert15/NOTES.md, Section 4, written from the mathematical text, and a proof that a zero exists.
Contraction test: T(x) = x - Y F(x) on the box |x - x0|_inf <= R.  If |Y F(x0)| <= delta, |1 - Y F'(x)| <= kappa < 1 on the box and
delta + kappa R <= R, then T maps the box into itself and contracts: exactly one zero in the box, |x* - x0| <= delta/(1-kappa),
Y and F'(x) are nonsingular.  F has rational coefficients, so the coordinates of the zero are algebraic numbers."""
from fractions import Fraction as Q
from math import comb
import mpmath as mp
from numbers15 import Ball, P, ONE

NAMES = "d w m1 m2 m3 X2 X3 X4 l1 l2 l3 k1 k2 k3 k4 r0 r1 r2 r3 r4".split()
START = "0.466238504357 0.793610835686 0.196347574937 0.382917447051 0.590895490752 0.585928676044 -0.046551645197 0.938886847591".split()


class Jet:
    """value and gradient, over any number type"""
    __slots__ = ("v", "g")

    def __init__(self, v, g):
        self.v, self.g = v, g

    def __add__(s, o):
        if isinstance(o, Jet):
            return Jet(s.v + o.v, [a + b for a, b in zip(s.g, o.g)])
        return Jet(s.v + o, s.g)
    __radd__ = __add__

    def __neg__(s): return Jet(-s.v, [-a for a in s.g])
    def __sub__(s, o): return s + (-o)
    def __rsub__(s, o): return (-s) + o

    def __mul__(s, o):
        if isinstance(o, Jet):
            return Jet(s.v * o.v, [a * o.v + s.v * b for a, b in zip(s.g, o.g)])
        return Jet(s.v * o, [a * o for a in s.g])
    __rmul__ = __mul__


def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] = r[i + j] + x * y
    return r


def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def pJ(a, c):
    """integral from 0; c(n, d) = the number n/d"""
    return [0] + [x * c(1, i + 1) for i, x in enumerate(a)]


def equations(x, c, rhs=1):
    d, w, m1, m2, m3, X2, X3, X4, l1, l2, l3, k1, k2, k3, k4, r0, r1, r2, r3, r4 = x
    one = c(1, 1)
    pi = [0, one]
    for m in (m1, m2, m3):
        pi = pmul(pi, [-m, one])                           # pi(t) = t (t-m1)(t-m2)(t-m3)
    # moments of the weight pi(1-s): mom[k] = int_0^1 pi(t) (1-t)^k dt
    mom = []
    for k in range(13):
        mom.append(sum((pi[i] * c(*_beta(i, k)) for i in range(1, 5)), 0))
    psi = lambda f: sum((a * mom[i] for i, a in enumerate(f) if not (isinstance(a, int) and a == 0)), 0)
    X5 = 1 - w
    p4 = [-X5, one]                                        # p_i = product of (s - X_u), u > i, u <= 5
    p3 = pmul([-X4, one], p4)
    p2 = pmul([-X3, one], p3)
    p1 = pmul([-X2, one], p2)
    J = lambda f: pJ(f, c)
    T = lambda f: psi(pmul(p1, J(f)))
    s = [0, one]
    q = pmul(s, pmul([-d, one], [-d, 2 * one]))            # s (s-d)(2s-d)
    eqs = [T(J(q)), T(J(J(q))), T(J(pmul(s, q)))]          # (A)
    for e in range(1, 6):                                  # (B), (C) on s, ..., s^5 (f(0) takes care of 1)
        f = [0] * e + [one]
        Tf, P1s, P1 = T(f), psi(pmul(p1, pmul(s, f))), psi(pmul(p1, f))
        eqs.append(psi(pmul(p2, J(f))) - l1 * Tf - l2 * P1s - l3 * P1)
        eqs.append(psi(pmul(p3, J(f))) - k1 * Tf - k2 * P1s - k3 * P1 - k4 * psi(pmul(p2, f)))
    pr = pmul(pi, [r0, r1, r2, r3, r4])                    # (D): int_0^1 pi r t^k dt = 1, k = 0..6
    for k in range(7):
        eqs.append(sum((pr[i] * c(1, i + k + 1) for i in range(1, len(pr))), 0) - rhs)
    assert len(eqs) == 20
    return eqs


def _beta(i, k):
    """int_0^1 t^i (1-t)^k dt = i! k!/(i+k+1)!"""
    f = Q(1, (i + k + 1) * comb(i + k, k))
    return f.numerator, f.denominator


def jets(x, one, zero):
    return [Jet(v, [one if i == j else zero for j in range(20)]) for i, v in enumerate(x)]


def newton(start=START, rhs=None, verbose=True):
    mp.mp.prec = P + 60
    c = lambda n, d: mp.mpf(n) / d
    x = [mp.mpf(v) for v in start] + [mp.mpf(0)] * 12
    # the last 12 unknowns enter linearly: least squares for the start
    e = equations(jets(x, mp.mpf(1), mp.mpf(0)), c)
    B = mp.matrix(17, 12); r = mp.matrix(17, 1)
    for i in range(17):
        r[i] = -e[i + 3].v
        for j in range(12):
            B[i, j] = e[i + 3].g[j + 8]
    y = mp.lu_solve(B, r)
    x = x[:8] + [y[i] for i in range(12)]
    for it in range(14):
        e = equations(jets(x, mp.mpf(1), mp.mpf(0)), c)
        Jm = mp.matrix([[g for g in a.g] for a in e])
        dx = mp.lu_solve(Jm, mp.matrix([-a.v for a in e]))
        x = [a + b for a, b in zip(x, dx)]
        n = max(abs(v) for v in dx)
        if verbose:
            print("  Newton step", it, mp.nstr(n, 3))
        if n < mp.mpf(2) ** (-P + 60):
            break
    return x, Jm


def tomid(v):
    return int(mp.nint(v * mp.mpf(ONE)))


def prove(x, Jm, logR, rhs=1, verbose=True):
    """x: midpoints (mpf).  Returns the enclosure of the zero or None."""
    Y = mp.inverse(Jm)
    Y = [[Ball(tomid(Y[i, j])) for j in range(20)] for i in range(20)]
    x0 = [tomid(v) for v in x]
    c = lambda n, d: Ball.of(Q(n, d))
    R = 1 << (P - logR)
    F0 = [Ball.of(e) for e in equations([Ball(m) for m in x0], c, rhs)]
    box = equations(jets([Ball(m, R) for m in x0], Ball.of(1), Ball.of(0)), c, rhs)
    delta = kappa = 0
    for i in range(20):
        t = sum((Y[i][k] * F0[k] for k in range(20)), Ball.of(0))
        delta = max(delta, abs(t.m) + t.r)
        row = 0
        for j in range(20):
            t = Ball.of(1 if i == j else 0)
            for k in range(20):
                t = t - Y[i][k] * box[k].g[j]
            row += abs(t.m) + t.r
        kappa = max(kappa, row)
    ok = kappa < ONE and delta * ONE + kappa * R <= R * ONE
    if verbose:
        show = lambda v: mp.nstr(mp.mpf(v) / ONE, 3)
        print(f"  R = 2^-{logR}: |Y F(x0)| <= {show(delta)}, |1 - Y F'| <= {show(kappa)} on the box:", "zero proved" if ok else "TEST FAILS")
    if not ok:
        return None
    rad = -((-delta * ONE) // (ONE - kappa))
    return [Ball(m, rad) for m in x0]


def zero(logR=700, verbose=False):
    x, Jm = newton(verbose=verbose)
    z = prove(x, Jm, logR, verbose=verbose)
    assert z is not None
    return z


if __name__ == "__main__":
    print("zero of the 20 equations")
    x, Jm = newton()
    z = prove(x, Jm, 700)
    for n, b in zip(NAMES, z):
        print(f"  {n:3s} = {mp.nstr(mp.mpf(b.m)/ONE, 30):>36s}  radius {mp.nstr(mp.mpf(b.r)/ONE, 3)}")
    sv = mp.svd_r(Jm, compute_uv=False)
    print("singular values of F' (not rigorous): largest", mp.nstr(max(sv), 3), " smallest", mp.nstr(min(sv), 3))
    print("the same zero in large boxes (region of uniqueness):")
    for L in (60, 50, 40, 30):
        prove(x, Jm, L)
    print("negative controls (all must fail):")
    y = list(x); y[5] += mp.mpf(10) ** -30
    assert prove(y, Jm, 700) is None
    assert prove(x, Jm, 700, rhs=1 + Q(1, 10 ** 60)) is None
    y = [mp.mpf(v) for v in START] + x[8:]
    assert prove(y, Jm, 700) is None
    print("comparison with the center in param.json (data only):")
    import json
    d = json.load(open("../../moderate/cert15/param.json"))
    assert d["names"] == NAMES
    ce = [mp.mpf(int(a)) / mp.mpf(2) ** d["bits"] for a in d["center"]]
    # there r is written in powers of 1-t
    r = [sum(ce[15 + i] * comb(i, j) * (-1) ** j for i in range(j, 5)) for j in range(5)]
    print("  largest difference", mp.nstr(max(abs(a - b) for a, b in zip(ce[:15] + r, x)), 3))
