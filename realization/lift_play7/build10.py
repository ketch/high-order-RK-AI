"""Exact construction of the k = 10 play of ../relaxed_games/logs/r10_304_best.json (d = (0,0,1,2,4,6,8,10,13,16,20), 31 stages,
special nodes at stages 10, 12, 14, 17, 19, 21).

usage: python3 build10.py seed out.json
Stages 1-12 as in exact_build.py (stage 12 tuned by the parameter p, rational root of C(p)).  Later stages: generic ones random;
at a special stage of order H the special nodes are the roots of P(x) = gcd of det(R1 M(x) R2) for three random compressions of
the matrix M(x) of W_x(H) in coordinates of U_H (M(x) = M0 - x M1, rank below the generic rank r exactly at special x).
Roots at 0 and at used nodes are divided out; a linear factor gives a node in the current field; an irreducible quadratic over Q
moves the whole play to K = Q[a]/(g).  Every move is checked exactly (gengine.GState.apply).
"""
import sys, json, random, time
from flint import fmpq, fmpq_poly
from gengine import QField, RFField, NFField, GState, embed, coords, det, rank, dot
from construct import opening, middle, stage_unique, generic_move, interp, pdivlin

PAT10 = [(10, 0), (1, 1), (2, 2), (3, 2), (3, 3), (4, 4), (4, 3), (5, 4), (5, 4), (6, 5), (6, 5), (7, 6), (7, 5), (8, 6), (7, 6),
         (8, 7), (9, 7), (8, 7), (9, 8), (9, 8), (10, 8), (9, 8), (10, 9), (10, 9), (10, 9), (10, 9), (10, 10), (10, 10), (10, 10),
         (10, 10), (10, 10)]
SPECIAL = {10, 12, 14, 17, 19, 21}


def pgcd(F, a, b):
    """gcd of polynomials (coefficient lists, low to high) over a field; monic."""
    def trim(p):
        p = list(p)
        while p and F.iszero(p[-1]):
            p.pop()
        return p

    def pmod(a, b):
        a = list(a)
        while len(a) >= len(b):
            if F.iszero(a[-1]):
                a.pop(); continue
            f = a[-1] / b[-1]
            sh = len(a) - len(b)
            for i in range(len(b)):
                a[sh + i] = a[sh + i] - f * b[i]
            a.pop()
            a = trim(a)
        return trim(a)
    a, b = trim(a), trim(b)
    while b:
        a, b = b, pmod(a, b)
    lc = a[-1]
    return [c / lc for c in a]


def qsqrt(r):
    """square root of a rational number if it is a square, else None"""
    from math import isqrt
    r = fmpq(r)
    if r < 0:
        return None
    a, b = int(r.p), int(r.q)
    sa, sb = isqrt(a), isqrt(b)
    return fmpq(sa, sb) if sa * sa == a and sb * sb == b else None


def nf_sqrt(K, D):
    """square root of D in K = Q[a]/(a^2 + g1 a + g0), or None.  s = m + n a, s^2 = (m^2 - g0 n^2) + (2mn - g1 n^2) a."""
    assert K.g.degree() == 2
    g0, g1 = K.g[0], K.g[1]
    u = D.p[0] if D.p.degree() >= 0 else fmpq(0)
    v = D.p[1] if D.p.degree() >= 1 else fmpq(0)
    if v == 0:
        m = qsqrt(u)
        if m is not None:
            return K.from_q(m)
    A, B, C = g1 * g1 - 4 * g0, 2 * v * g1 - 4 * u, v * v
    for N in fmpq_poly([C, B, A]).roots() if A != 0 else ([(-C / B, 1)] if B != 0 else []):
        N = fmpq(N[0])
        if N == 0:
            continue
        n = qsqrt(N)
        if n is None:
            continue
        m = (v + g1 * N) / (2 * n)
        s = K.from_q(m) + K.from_q(n) * K.a
        if K.iszero(s * s - D):
            return s
    return None


def special_poly(S, H, rnd):
    """monic polynomial whose roots are the nodes x with rank W_x(H) below the generic rank; returns (poly, generic rank)."""
    F, k = S.F, S.k
    B = S.U[H]
    A = S.U[H - 1]
    cJ = [coords(F, B, S.J(w)) for w in A]
    cT = [coords(F, B, S.tm(w, F.zero)) for w in A]
    cW = [coords(F, B, w) for w in A]
    M = lambda x: cJ + [[a - x * b for a, b in zip(r1, r2)] for r1, r2 in zip(cT, cW)]
    xs = [F.c(rnd.randint(10**5, 10**6), rnd.randint(1, 97)) for _ in range(3)]
    r = max(rank(F, M(x), len(B)) for x in xs)
    nr = len(cJ) * 2
    g = None
    for _ in range(3):
        R1 = [[F.c(rnd.randint(-9, 9)) for _ in range(nr)] for _ in range(r)]
        R2 = [[F.c(rnd.randint(-9, 9)) for _ in range(r)] for _ in range(len(B))]

        def dA(x):
            Mx = M(x)
            P = [[dot(F, R1[i], [Mx[m][j] for m in range(nr)]) for j in range(len(B))] for i in range(r)]
            return det(F, [[dot(F, P[i], [R2[j][c] for j in range(len(B))]) for c in range(r)] for i in range(r)])
        pts = [F.c(i + 1) for i in range(r + 1)]
        p = interp(F, pts, [dA(x) for x in pts])
        g = p if g is None else pgcd(F, g, p)
    return g, r


def strip_known(F, g, known):
    for x0 in known:
        while len(g) > 1:
            qt, rem = pdivlin(F, g, x0)
            if not F.iszero(rem):
                break
            g = qt
    return g


def enc(c):
    if isinstance(c, fmpq):
        return [str(c)]
    return [str(t) for t in c.p.coeffs()] or ['0']


def main():
    seed, outf = int(sys.argv[1]), sys.argv[2]
    rnd = random.Random(seed)
    Q, R = QField(), RFField()
    t0 = time.time()
    S8, y, c1, c2 = opening(10, Q, rnd, PAT10)
    x11 = fmpq(rnd.choice([-1, 1]) * rnd.randint(1, 30), rnd.randint(1, 5))
    S8r = embed(S8, R, R.from_q)
    _, _, _, C, _ = middle(S8r, R.from_q(y), [R.from_q(a) + R.p * R.from_q(b) for a, b in zip(c1, c2)], R.from_q(x11))
    _, fac = C.n.factor()
    print('C(p) numerator factors (degree, multiplicity):', [(g.degree(), e) for g, e in fac], flush=True)
    S = None
    for g, e in fac:
        if g.degree() == 1 and e == 1:
            p = -g[0] / g[1]
            S11, z, f, Ck, _ = middle(S8, y, [a + p * b for a, b in zip(c1, c2)], x11)
            if S11.isused(z):
                continue
            S12, L = stage_unique(S11, z, 7, 6)
            if L == 6:
                S = S12
                break
    assert S is not None, 'no rational p'
    F = Q
    field_poly = None
    i = 12
    while i < len(PAT10):
        H, L = PAT10[i]
        st = i + 1
        if st in SPECIAL:
            g, r = special_poly(S, H, rnd)
            g = strip_known(F, g, [F.zero] + list(S.used))
            deg = len(g) - 1
            print('stage %d (H=%d): generic rank %d, special polynomial after removing 0 and used nodes: degree %d' % (st, H, r, deg), flush=True)
            cands = []
            if deg == 1:
                cands = [-g[0] / g[1]]
            elif deg == 2 and F is Q:
                gp = fmpq_poly([g[0], g[1], g[2]])
                _, fq = gp.factor()
                if len(fq) == 2:
                    cands = [-h[0] / h[1] for h, _ in fq]
                else:
                    print('  quadratic special polynomial irreducible over Q: %s; discriminant %s; moving to K = Q[a]/(g)'
                          % (gp, g[1] ** 2 - 4 * g[0] * g[2]), flush=True)
                    K = NFField(gp)
                    S = embed(S, K, K.from_q)
                    F, field_poly = K, gp
                    a = K.a
                    cands = [a, -a - K.from_q(g[1] / g[2])]
            elif deg == 2 and F is not Q:
                D = g[1] * g[1] - 4 * g[0] * g[2]
                sq = nf_sqrt(F, D)
                assert sq is not None, 'stage %d: quadratic special polynomial irreducible over K (further extension needed)' % st
                assert F.iszero(sq * sq - D)
                print('  the quadratic splits over K', flush=True)
                cands = [(-g[1] + sq) / (2 * g[2]), (-g[1] - sq) / (2 * g[2])]
            else:
                raise AssertionError('special polynomial of degree %d' % deg)
            T = None
            for x in cands:
                if S.isused(x):
                    continue
                T = generic_move(S, H, L, rnd, node=x, tries=1)
                if T is not None:
                    break
            assert T is not None, 'stage %d: no special node cuts [%d,%d]' % (st, L, H)
            S = T
        else:
            T = None
            for _ in range(10):
                T = generic_move(S, H, L, rnd)
                if T is not None:
                    break
            assert T is not None, 'generic stage %d failed' % st
            S = T
        i += 1
    S.check_closure()
    assert len(S.U[10]) == 0 and S.d() == [0, 0, 1, 2, 4, 6, 8, 10, 13, 16, 20], S.d()
    print('SUCCESS over %s: d = %s  [%.1f s]' % (F.name, S.d(), time.time() - t0), flush=True)
    json.dump({'seed': seed, 'field_poly': None if field_poly is None else [str(c) for c in field_poly.coeffs()],
               'encoding': 'each scalar is a list [c0, c1, ...] of rationals: c0 + c1 a + ..., a a root of field_poly (low to high)',
               'results': [{'k10': [[enc(x), H, [enc(c) for c in nu]] for x, H, nu in S.moves]}]}, open(outf, 'w'))
    print('written', outf)


main()
