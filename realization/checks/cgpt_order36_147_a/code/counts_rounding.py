"""Check A of cgpt/order36-gap: exact bookkeeping of the 147-stage construction and a test of the outward rounding
used by `reduce.py ... pencil36` (5,000 -> 2,600 fractional bits).

Run: python3 -I counts_rounding.py TABLEAU   (laptop, a few seconds). Own code; nothing from cgpt/ is imported.

Notation: P_j = polynomials of degree <= j; E_x f = f(x); M_i f = int_0^1 t^i f; U_j = common kernel in P_j of the
available functionals of degree >= j (a functional of degree k restricts to every P_j, j <= k).
"""
import random, sys
from fractions import Fraction as F


def rank(rows):
    M = [list(map(F, r)) for r in rows]
    rk = 0
    for j in range(len(M[0]) if M else 0):
        piv = next((i for i in range(rk, len(M)) if M[i][j] != 0), None)
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        for i in range(len(M)):
            if i != rk and M[i][j] != 0:
                f = M[i][j] / M[rk][j]
                M[i] = [x - f * y for x, y in zip(M[i], M[rk])]
        rk += 1
    return rk


def E(x, d): return [F(x) ** k for k in range(d + 1)]
def M1(i, d): return [F(1, k + i + 1) for k in range(d + 1)]


def seed_functionals(q, j):
    """reflected order-q seed plus endpoint: E_0 (every degree), E_1 (degree q), M_i (degree q-1-i)"""
    return [E(0, j)] + ([E(1, j)] if j <= q else []) + [M1(i, j) for i in range(0, q - j)]


# ---------------------------------------------------------------- adjoint bookkeeping
q, e, I = 18, 17, 7
counts_old = [(11, 1), (12, 2), (13, 3), (14, 4), (15, 5), (16, 7)]
counts_new = [(11, 1), (12, 2), (13, 3), (14, 4), (15, 5), (16, 6)]
for name, counts in (('148 (previous, fixed nodes)', counts_old), ('147 (pencil36)', counts_new)):
    d = {j: (j + 1) - rank(seed_functionals(q, j)) for j in range(1, q + 1)}
    for deg, mult in counts:
        for _ in range(mult):
            assert 2 * d[deg - 1] <= deg, ('generic row overdetermined', deg)
            for j in range(1, deg + 1):
                if d[j] > 0:
                    d[j] -= 1
    k = d[e - 1]
    levels = []
    for m in range(I, 0, -1):          # h = I = 7 preparations, m = 7, ..., 1
        opts = (m + 1) + (m - 1)       # F_0..F_m and psi_1..psi_{m-1}
        levels.append((m, k, opts, opts - k))
        k -= 1 if k > 0 else 0
    assert k == 0
    Ue = (e + 1) - rank(seed_functionals(q, e)) - I - 1
    adj = 40 + sum(mlt for _, mlt in counts) + I + 1 + I
    print('[X] %s: dim U_16 before the generic degree-16 rows %d; before preparation m = 7..1: %s' %
          (name, (16 + 1) - rank(seed_functionals(q, 16)), [lv[1] for lv in levels]))
    print('    options 2m, space left by the k integration equations 2m-k: %s' % [(lv[2], lv[3]) for lv in levels])
    print('    dim U_17 after the base row %d (= I = %d chain stages close it); adjoint stages 40+%d+%d+1+%d = %d' %
          (Ue, I, sum(mlt for _, mlt in counts), I, I, adj))
    if name.startswith('147'):
        assert all(lv[1] == lv[0] and lv[3] == lv[0] for lv in levels), 'square pencil of size m at level m'
        assert Ue == I and adj == 76
    else:
        assert all(2 * lv[1] <= lv[2] - 1 for lv in levels) and adj == 77

n = 17
g = 11
print('[X] Theorem E: n = %d, e = %d, g = %d marks, I = n+1-g = %d, order n+e+2 = %d, 2n+3 = %d >= p+1 = %d, e <= n: %s'
      % (n, e, g, n + 1 - g, n + e + 2, 2 * n + 3, n + e + 3, e <= n))
assert n + 1 - g == I and n + e + 2 == 36 and 2 * n + 3 >= 37
print('[X] stages 71 + 76 = %d' % (71 + 76))

# ---------------------------------------------------------------- outward rounding (reduce.py, pencil36)
def rounded(m, r, factor):       # verbatim logic of reduce.py
    center, rem = divmod(m, factor)
    return center, (rem + r + factor - 1) // factor

random.seed(5)
tests = 0
for hi, lo in ((12, 4), (20, 9), (5000, 2600)):
    factor = 1 << (hi - lo)
    for _ in range(20000 if hi < 100 else 2000):
        m = random.randint(-(1 << (hi + 3)), 1 << (hi + 3))
        r = random.choice([0, 1, random.randint(0, factor * 4), random.randint(0, 1 << (hi + 1))])
        C, R = rounded(m, r, factor)
        # [m - r, m + r] 2^-hi must lie in [C - R, C + R] 2^-lo, i.e. [m-r, m+r] in [(C-R) factor, (C+R) factor]
        assert (C - R) * factor <= m - r and m + r <= (C + R) * factor, (hi, lo, m, r, C, R)
        assert R >= 0
        tests += 1
# exhaustive on a small grid, including negative centers
for m in range(-300, 301):
    for r in range(0, 40):
        C, R = rounded(m, r, 16)
        assert (C - R) * 16 <= m - r and m + r <= (C + R) * 16
        tests += 1
print('[X] outward rounding: %d cases (random and exhaustive small grid, negative centers included), all enclosed' % tests)

# ---------------------------------------------------------------- tableau structure
if len(sys.argv) > 1:
    A, b = {}, {}
    for line in open(sys.argv[1]):
        w = line.split()
        if not w or w[0].startswith('#'):
            continue
        if w[0] == 'a':
            i, j = int(w[1]), int(w[2])
            assert 1 <= j < i and (i, j) not in A
            A[i, j] = w[3]
        else:
            assert w[0] == 'b' and int(w[1]) not in b
            b[int(w[1])] = w[2]
    s = max(b)
    assert sorted(b) == list(range(1, s + 1)) and max(i for i, _ in A) == s
    print('[X] tableau: %d stages (b_1..b_%d all present), %d listed a_ij, all strictly lower triangular, '
          'max row index %d; zero b entries: %d' % (s, s, len(A), max(i for i, _ in A), sum(F(v) == 0 for v in b.values())))
