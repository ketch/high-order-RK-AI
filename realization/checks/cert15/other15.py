"""(a) the second method from the same zero (w and 1-X_4 exchanged); (b) comparison with explicit2/methods/erk15_30_b.txt (removed 2026-12-12; see realization/cleanup/METHODS.md);
(c) the 49-stage method of order 20: numerical test of the hypotheses of Theorem F on the tableau"""
from fractions import Fraction as Q
import mpmath as mp
from numbers15 import Ball, sqrt_ball, ONE
from zero15 import zero, equations
from construct15 import build, PAR
import treetest

z = zero()
y = list(z); y[1], y[7] = 1 - z[7], 1 - z[1]
assert all(Ball.of(e).has0() for e in equations(y[:8] + z[8:], lambda n, d: Ball.of(Q(n, d))))
import itertools
ok = []
for ro in itertools.permutations(range(3)):
    for s1 in (Q(57, 100), Q(43, 100)):
        try:
            rows, b, rec, _ = build(Ball, sqrt_ball(21), y, dict(PAR, roles=list(ro), s1=s1))
            ok.append((ro, str(s1), f"{max(x.up() for r in rows for x in r.values()):.3g}"))
        except ArithmeticError as e:
            ok.append((ro, str(s1), str(e)))
print("(a) w and 1-X_4 exchanged: the 20 equations hold; (roles, s1, max|a|):", ok)
A, b = treetest.read("../../moderate/explicit2/methods/erk15_30_b.txt")  # erk15_30_b.txt removed 2026-12-12; see realization/cleanup/METHODS.md
c = [float(sum(r)) for r in A]
want = dict(m1=z[2], m2=z[3], m3=z[4], w=y[1], one_minus_X4=1 - y[7])
print("(b) nodes of erk15_30_b.txt nearest to", {k: (round(float(v), 10), min(abs(float(v) - x) for x in c)) for k, v in want.items()})


def stage_tests(fn, n1, top, bits=600):
    """valuations of the stage errors through h^top, and the vectors Phi of the first n1 stages"""
    A, b = treetest.read(fn)
    s = len(b)
    one = 1 << bits
    f = lambda x: (x.numerator << bits) // x.denominator
    AA = [[(j, f(x)) for j, x in enumerate(r) if x] for r in A]
    c = [sum(x for _, x in r) for r in AA]
    val, size = [top + 1] * s, [0.0] * s
    phis = []
    phi, aphi, big, gch, by = [[one] * s], [], [-1], [1], {1: [0]}

    def finish(i, n):
        v = phi[i]
        a = [sum(x * v[j] for j, x in r) >> bits for r in AA]
        aphi.append(a)
        g = gch[i] * n
        for k in range(s):
            cp = one
            for _ in range(n):
                cp = cp * c[k] >> bits
            err = abs(float(Q(a[k] * g - cp, one)))
            if err > 1e-25:
                val[k] = min(val[k], n)
            elif n < val[k]:
                size[k] = max(size[k], err)
        phis.append((n, g, v[:n1]))
    finish(0, 1)
    for n in range(2, top + 1):
        by[n] = []
        for k in range(1, n):
            for ch in by[k]:
                for tp in by[n - k]:
                    if big[tp] <= ch:
                        phi.append([p * q >> bits for p, q in zip(phi[tp], aphi[ch])]); big.append(ch); gch.append(gch[tp] * gch[ch] * k)
                        by[n].append(len(phi) - 1); finish(len(phi) - 1, n)
    return c, val, max(size), phis, one


def front(phis, n1, j, one, bits=600):
    """k-rows of order j: r.Phi(t) gamma(t)/|t| = nu(s^(|t|-1)), |t| <= j+1.  Rank test: are all functionals on P_j available?"""
    mp.mp.prec = bits
    M = [[mp.mpf(x) * g / n / one for x in v] + [mp.mpf(int(d == n - 1)) for d in range(j + 1)] for n, g, v in phis if n <= j + 1]
    r = 0
    piv = []
    for col in range(n1):
        k = max(range(r, len(M)), key=lambda i: abs(M[i][col]))
        if abs(M[k][col]) < mp.mpf(10) ** -45:
            continue
        M[r], M[k] = M[k], M[r]
        piv.append(abs(M[r][col]))
        for i in range(r + 1, len(M)):
            if M[i][col]:
                f = M[i][col] / M[r][col]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        r += 1
    rest = max(abs(x) for row in M[r:] for x in row[n1:])
    return r, mp.nstr(min(piv), 3), mp.nstr(rest, 3)


c, val, sz, phis, one = stage_tests("../../moderate/explicit2/methods/erk20_49_a.txt", 26, 11)  # erk20_49_a.txt removed 2026-12-12; see realization/cleanup/METHODS.md
cf = [float(Q(x, one)) for x in c]
print("(c) order 20, 49 stages: valuations of the stage errors (12: none through h^11):", val, " largest defect below them", sz)
for i in range(26):
    if val[i] >= 10:
        print(f"    stage {i+1}: node {cf[i]:.12f}, valuation {val[i]}")
print("    first 26 stages, order 9: (rank, smallest pivot, inconsistency) =", front(phis, 26, 9, one))
print("    control, order 10:", front(phis, 26, 10, one))
mp.mp.dps = 30
lob = sorted((1 + x) / 2 for x in mp.polyroots(mp.taylor(lambda x: mp.diff(lambda u: mp.legendre(10, u), x), 0, 9)[::-1], maxsteps=200, extraprec=200))
print("    interior 11-point Lobatto nodes:", [mp.nstr(x, 12) for x in lob])
