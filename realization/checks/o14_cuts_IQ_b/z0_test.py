"""Nodes where the linear system Sigma drops rank (the locus Z0 not covered by the closure argument), modulo a
small prime p (> 205 so that the deformation evaluation of I has enough nodes): c = 1, G fixed, all (Y, X) in
GF(p)^2 with rank Sigma <= 4; at a few of them take a random S in the (>= 3-dimensional) solution space and
evaluate I(S) by deformation (i_eval_mod-style), together with J4(S).  The multigraded-resultant argument predicts
I(S) J4(S) = 0 at every such point.
usage: python3 z0_test.py P G NPOINTS SEED"""
import random
import sys
from fractions import Fraction
import sympy as sp
from lib import resultants_at

p, G0, npts, seed = map(int, sys.argv[1:5])
inv = lambda a: pow(a % p, -1, p)


def pmulm(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] = (r[i + j] + x * y) % p
    return r


def Jm(a):              # coefficient list index = power
    return [0] + [a[i] * inv(i + 1) % p for i in range(len(a))]


def rows(G, c, Y, X):
    e = pmulm(pmulm([-c, 1], [-Y, 1]), [-X, 1])
    h = pmulm(pmulm([0, 1], [-c * inv(2), 1]), e)
    tg = [-G, 1]
    polys = [pmulm(tg, pmulm([0] * (1 + i) + [1], e)) for i in range(3)] + [Jm(Jm(h)), pmulm(tg, Jm(h))]
    out = []
    for P in polys:
        P = P + [0] * (8 - len(P))
        assert P[0] == 0 and not any(P[8:])
        out.append([x % p for x in P[1:8]])
    return out


def rank_null(M):
    M = [r[:] for r in M]
    n, m = len(M), len(M[0])
    piv = []
    r = 0
    for col in range(m):
        pr = next((i for i in range(r, n) if M[i][col]), None)
        if pr is None:
            continue
        M[r], M[pr] = M[pr], M[r]
        iv = inv(M[r][col])
        M[r] = [x * iv % p for x in M[r]]
        for i in range(n):
            if i != r and M[i][col]:
                f = M[i][col]
                M[i] = [(x - f * y) % p for x, y in zip(M[i], M[r])]
        piv.append(col)
        r += 1
    free = [j for j in range(m) if j not in piv]
    basis = []
    for fj in free:
        v = [0] * m
        v[fj] = 1
        for i, pc in enumerate(piv):
            v[pc] = -M[i][fj] % p
        basis.append(v)
    return r, basis


def interp_mod(xs, ys):
    n = len(xs)
    res = [0] * n
    for i in range(n):
        num = [1]
        den = 1
        for j in range(n):
            if j != i:
                num = [((num[k - 1] if k > 0 else 0) - xs[j] * (num[k] if k < len(num) else 0)) % p
                       for k in range(len(num) + 1)]
                den = den * (xs[i] - xs[j]) % p
        co = ys[i] * inv(den) % p
        for k in range(n):
            res[k] = (res[k] + co * num[k]) % p
    return res


Fp = lambda v: v.numerator * inv(v.denominator) % p
l = sp.Symbol('l')


def I_at(S, d):
    xs = list(range(1, 206))
    vals = [resultants_at([Fraction(s + x * dd) for s, dd in zip(S, d)]) for x in xs]
    R = sp.Poly(list(reversed(interp_mod(xs[:202], [Fp(v[0]) for v in vals[:202]]))), l, modulus=p)
    Rde = sp.Poly(list(reversed(interp_mod(xs[:25], [Fp(v[1]) for v in vals[:25]]))), l, modulus=p)
    j4 = sp.Poly(list(reversed(interp_mod(xs[:5], [Fp(v[2]) for v in vals[:5]]))), l, modulus=p)
    for x, v in zip(xs[202:], vals[202:]):
        assert R.eval(x) % p == Fp(v[0])
    q, r = R.div(Rde ** 3 * j4 ** 15)
    assert r.is_zero
    return int(q.eval(0)) % p, int(j4.eval(0)) % p, int(Rde.eval(0)) % p


rnd = random.Random(seed)
if G0 < 0:
    allpts = []
    for Gv in range(p):
        for Yv in range(p):
            for Xv in range(p):
                rk, ker = rank_null(rows(Gv, 1, Yv, Xv))
                if rk < 5:
                    allpts.append((Gv, Yv, Xv, rk))
    nd = [z for z in allpts if len({1, z[1], z[2]}) == 3 and 0 not in (z[1], z[2])]
    print('[M] p = %d, c = 1, all G: %d node triples (G, Y, X) with rank Sigma < 5; %d with 1, Y, X distinct and '
          'nonzero' % (p, len(allpts), len(nd)))
    print('    degenerate ones by type: Y=0,X=1: %d; X=0,Y=1: %d; other: %s'
          % (sum(1 for z in allpts if (z[1], z[2]) == (0, 1)), sum(1 for z in allpts if (z[1], z[2]) == (1, 0)),
             [z for z in allpts if (z[1], z[2]) not in ((0, 1), (1, 0))][:40]))
    print('    nondegenerate:', nd[:60])
    sys.exit(0)
found = []
for Yv in range(p):
    for Xv in range(p):
        rk, ker = rank_null(rows(G0, 1, Yv, Xv))
        if rk < 5:
            found.append((Yv, Xv, rk, ker))
print('[M] p = %d, c = 1, G = %d: %d pairs (Y, X) in GF(p)^2 with rank Sigma < 5' % (p, G0, len(found)))
nondeg = [z for z in found if len({1, z[0], z[1]}) == 3 and 0 not in (z[0], z[1])]
print('    of which with 1, Y, X distinct and nonzero: %d; ranks: %s' % (len(nondeg), sorted({z[2] for z in found})))
print('    sample:', [(z[0], z[1], z[2]) for z in found[:30]])
for Yv, Xv, rk, ker in rnd.sample(nondeg, min(npts, len(nondeg))):
    coefs = [rnd.randrange(1, p) for _ in ker]
    S = [sum(a * v[j] for a, v in zip(coefs, ker)) % p for j in range(7)]
    assert all(sum(x * y for x, y in zip(rw, S)) % p == 0 for rw in rows(G0, 1, Yv, Xv))
    d = [rnd.randrange(1, p) for _ in range(7)]
    Iv, j4, rde = I_at(S, d)
    print('  (Y, X) = (%d, %d), rank %d, kernel dim %d: random S in kernel: I(S) = %d, J4(S) = %d, Res(D,E)(S) = %d'
          % (Yv, Xv, rk, len(ker), Iv, j4, rde))
