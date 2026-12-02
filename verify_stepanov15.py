"""Exact check of the order conditions for Stepanov's explicit 15-stage RK method.

Data: data/stepanov15_order10.txt, from Zenodo doi:10.5281/zenodo.15429897
(md5 be9e5e3ba1ff8ed21124ad285d7d2fd5). Each line holds 9 integers n1..n9 that encode
    (n1 + n2 sqrt3 + n3 sqrt7 + n4 sqrt21 + n5 alpha + n6 beta
     + n7 sqrt7 alpha + n8 sqrt7 beta) / n9,
with alpha = sqrt((7 + 2 sqrt7)/21) and beta = sqrt((7 - 2 sqrt7)/21).
The lines are c (15 numbers), b (15 numbers), then the strictly lower part of A row by row.

Arithmetic is exact, in the field K = F(sqrt3), where F = Q(alpha) and alpha has
minimal polynomial 441 x^4 - 294 x^2 + 21. In K:
    sqrt7  = (21 alpha^2 - 7)/2,
    sqrt21 = sqrt3 * sqrt7,
    beta   = sqrt21 / (21 alpha),   since alpha*beta = sqrt21/21,
    1/alpha = 14 alpha - 21 alpha^3.
The script fails fast: an assertion stops it at the first inconsistency.

Usage: python3 verify_stepanov15.py [max_order]   (default 10)
"""
import sys
from fractions import Fraction as Fr
from functools import lru_cache
import mpmath as mp

# ---------- F = Q(alpha): elements are 4-tuples of Fractions (coefficients of 1, a, a^2, a^3)
# a^4 = (294 a^2 - 21)/441 = (2/3) a^2 - 1/21
A4 = (Fr(-1, 21), Fr(0), Fr(2, 3), Fr(0))


def f_add(x, y):
    return tuple(p + q for p, q in zip(x, y))


def f_mul(x, y):
    r = [Fr(0)] * 7
    for i, p in enumerate(x):
        if p:
            for j, q in enumerate(y):
                if q:
                    r[i + j] += p * q
    # reduce degrees 6, 5, 4 using a^4 = A4
    for d in (6, 5, 4):
        t = r[d]
        if t:
            r[d] = Fr(0)
            for k in range(4):
                r[d - 4 + k] += t * A4[k]
    return tuple(r[:4])


F0 = (Fr(0),) * 4
F1 = (Fr(1), Fr(0), Fr(0), Fr(0))

# ---------- K = F(sqrt3): elements are pairs (u, v) meaning u + v sqrt3
K0 = (F0, F0)
K1 = (F1, F0)


def k_add(x, y):
    return (f_add(x[0], y[0]), f_add(x[1], y[1]))


def k_mul(x, y):
    u = f_add(f_mul(x[0], y[0]), f_mul(f_mul(x[1], y[1]), (Fr(3), Fr(0), Fr(0), Fr(0))))
    v = f_add(f_mul(x[0], y[1]), f_mul(x[1], y[0]))
    return (u, v)


def k_scale(x, q):
    q = Fr(q)
    return (tuple(q * t for t in x[0]), tuple(q * t for t in x[1]))


def k_iszero(x):
    return all(t == 0 for t in x[0]) and all(t == 0 for t in x[1])


# basis elements in K
ALPHA = ((Fr(0), Fr(1), Fr(0), Fr(0)), F0)
SQRT3 = (F0, F1)
SQRT7 = ((Fr(-7, 2), Fr(0), Fr(21, 2), Fr(0)), F0)
SQRT21 = k_mul(SQRT3, SQRT7)
INV_ALPHA = ((Fr(0), Fr(14), Fr(0), Fr(-21)), F0)
BETA = k_scale(k_mul(SQRT21, INV_ALPHA), Fr(1, 21))

# sanity checks of the field model (exact)
assert k_mul(ALPHA, INV_ALPHA) == K1
assert k_mul(SQRT7, SQRT7) == k_scale(K1, 7)
assert k_mul(SQRT21, SQRT21) == k_scale(K1, 21)
assert k_mul(ALPHA, ALPHA) == k_scale(k_add(k_scale(K1, 7), k_scale(SQRT7, 2)), Fr(1, 21))
assert k_mul(BETA, BETA) == k_scale(k_add(k_scale(K1, 7), k_scale(SQRT7, -2)), Fr(1, 21))

# numerical model, used to check sign choices (alpha, beta > 0) and as an independent cross-check
mp.mp.dps = 60
NUM = {
    "sqrt3": mp.sqrt(3),
    "sqrt7": mp.sqrt(7),
    "alpha": mp.sqrt((7 + 2 * mp.sqrt(7)) / 21),
    "beta": mp.sqrt((7 - 2 * mp.sqrt(7)) / 21),
}
NUM["sqrt21"] = mp.sqrt(21)


def k_to_mp(x):
    a = NUM["alpha"]
    u = sum(mp.mpf(t.numerator) / t.denominator * a**i for i, t in enumerate(x[0]))
    v = sum(mp.mpf(t.numerator) / t.denominator * a**i for i, t in enumerate(x[1]))
    return u + v * NUM["sqrt3"]


assert abs(k_to_mp(BETA) - NUM["beta"]) < mp.mpf(10) ** -50, "beta sign/branch mismatch"
assert abs(k_to_mp(SQRT7) - NUM["sqrt7"]) < mp.mpf(10) ** -50

BASIS = [K1, SQRT3, SQRT7, SQRT21, ALPHA, BETA, k_mul(SQRT7, ALPHA), k_mul(SQRT7, BETA)]
BASIS_NUM = [1, NUM["sqrt3"], NUM["sqrt7"], NUM["sqrt21"], NUM["alpha"], NUM["beta"],
             NUM["sqrt7"] * NUM["alpha"], NUM["sqrt7"] * NUM["beta"]]


def decode(ns):
    assert len(ns) == 9 and ns[8] != 0
    x = K0
    for n, e in zip(ns[:8], BASIS):
        if n:
            x = k_add(x, k_scale(e, n))
    x = k_scale(x, Fr(1, ns[8]))
    xn = sum(n * e for n, e in zip(ns[:8], BASIS_NUM)) / ns[8]
    return x, xn


def load(path, s=15):
    rows = [list(map(int, line.split())) for line in open(path) if line.strip()]
    assert len(rows) == s + s + s * (s - 1) // 2, len(rows)
    vals = [decode(r) for r in rows]
    c = [v[0] for v in vals[:s]]
    b = [v[0] for v in vals[s:2 * s]]
    A = [[K0] * s for _ in range(s)]
    k = 2 * s
    for i in range(1, s):
        for j in range(i):
            A[i][j] = vals[k][0]
            k += 1
    # numerical copies for the cross-check
    cn = [v[1] for v in vals[:s]]
    bn = [v[1] for v in vals[s:2 * s]]
    An = [[mp.mpf(0)] * s for _ in range(s)]
    k = 2 * s
    for i in range(1, s):
        for j in range(i):
            An[i][j] = vals[k][1]
            k += 1
    for i in range(s):  # decoding must agree with the numerical model
        assert abs(k_to_mp(c[i]) - cn[i]) < mp.mpf(10) ** -40
    return c, b, A, cn, bn, An


# ---------- rooted trees: a tree is a sorted tuple of its children (each a tree)
@lru_cache(maxsize=None)
def trees(n):
    """All rooted trees with n vertices, as canonical nested tuples."""
    if n == 1:
        return [()]
    out = set()
    # children multiset: partition n-1 into child tree sizes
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


def main():
    pmax = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    c, b, A, cn, bn, An = load("data/stepanov15_order10.txt")
    s = len(b)

    # explicitness and row-sum condition
    for i in range(s):
        for j in range(i, s):
            assert k_iszero(A[i][j])
    rowsum_ok = all(k_add(c[i], k_scale(sum_k(A[i]), -1)) == K0 for i in range(s))
    print(f"c_i = sum_j a_ij for all i: {rowsum_ok}")
    print(f"c = {[float(x) for x in cn]}")

    counts = [len(trees(n)) for n in range(1, pmax + 1)]
    print(f"number of rooted trees of order 1..{pmax}: {counts}, total {sum(counts)}")

    # stage vectors: Phi(t)_i = prod over children u of (A Phi(u))_i ; leaves give A*1
    phi, Aphi = {}, {}
    phin, Aphin = {}, {}

    def get_phi(t):
        if t in phi:
            return phi[t], phin[t]
        v = [K1] * s
        vn = [mp.mpf(1)] * s
        for u in t:
            w, wn = get_Aphi(u)
            v = [k_mul(x, y) for x, y in zip(v, w)]
            vn = [x * y for x, y in zip(vn, wn)]
        phi[t], phin[t] = v, vn
        return v, vn

    def get_Aphi(t):
        if t in Aphi:
            return Aphi[t], Aphin[t]
        v, vn = get_phi(t)
        w = [K0] * s
        wn = [mp.mpf(0)] * s
        for i in range(s):
            acc = K0
            for j in range(i):
                if not k_iszero(A[i][j]) and not k_iszero(v[j]):
                    acc = k_add(acc, k_mul(A[i][j], v[j]))
            w[i] = acc
            wn[i] = sum((An[i][j] * vn[j] for j in range(i)), mp.mpf(0))
        Aphi[t], Aphin[t] = w, wn
        return w, wn

    failures = []
    maxres_num = mp.mpf(0)
    for n in range(1, pmax + 1):
        nfail = 0
        for t in trees(n):
            v, vn = get_phi(t)
            val = K0
            for bi, x in zip(b, v):
                val = k_add(val, k_mul(bi, x))
            res = k_add(val, k_scale(K1, Fr(-1, gamma(t))))
            resn = sum(bi * x for bi, x in zip(bn, vn)) - mp.mpf(1) / gamma(t)
            maxres_num = max(maxres_num, abs(resn))
            if not k_iszero(res):
                nfail += 1
                failures.append((n, t, float(k_to_mp(res))))
        print(f"order {n:2d}: {len(trees(n)):4d} trees, exact failures: {nfail}", flush=True)
    print(f"max |numerical residual| (60 digits): {mp.nstr(maxres_num, 5)}")
    if failures:
        print(f"{len(failures)} conditions fail; first few:")
        for f in failures[:5]:
            print("  ", f)
        sys.exit(1)
    print(f"ALL {sum(counts)} order conditions up to order {pmax} hold exactly.")


def sum_k(row):
    acc = K0
    for x in row:
        acc = k_add(acc, x)
    return acc


if __name__ == "__main__":
    main()
