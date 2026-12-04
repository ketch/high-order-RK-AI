"""Independent Python model of the Lean definitions in RKBound/Defs.lean, RKBound/Peel.lean and
RKBound/Gen/Defs.lean (Butcher 1975 formalization), for checking the *statements* of the sorried
lemmas of WP1-WP9 (lean/notes/gen_statements_check.md).

Transcribed from the Lean source (baseline copy of 2026-12-04), not from the blueprint.

Arithmetic: integers modulo the prime P = 2^31 - 1 (fast, numpy-compatible); an identity that
fails mod P is re-checked in exact rationals (class Q) before it is reported.

Conventions reproduced from Lean:
  * Vec K = N -> K is modelled by a list of length L (indices 0..L-1); a Tab by an L x L list of
    lists including the entries with j >= i (random, never used by mulA/peelB: if a definition
    used them by mistake the tests would see it).
  * mulA a v i = sum_{j<i} a i j v j;  peelB a s x j = sum_{i<s, j<i} x i a i j;
    dot s b v = sum_{i<s} b i v i.  All are exact for indices < L when s <= L.
  * Natural-number subtraction truncates: tsub(x, y) = max(x - y, 0).
  * lamG m [] = 1/m!, lamG m (A::w) = lamG m w / (|w|+m+1), lamG m (C::w) = lamG m w.
  * catMom n k = k!/(n+k+1)!.
  * A word Z1...Zl acts on column vectors as Z1(Z2(...(Zl v))): actG(w, v) applies the LAST
    letter first. lactG a c N w x applies the FIRST letter first (x^T Z1 ... Zl).
"""
from fractions import Fraction
from itertools import product
from math import factorial
import random

P = 2147483647  # 2^31 - 1, prime


def tsub(x, y):
    return x - y if x > y else 0


def inv(x):
    x %= P
    if x == 0:
        raise ZeroDivisionError("inverse of 0 mod P")
    return pow(x, P - 2, P)


def fmod(fr):
    """Fraction -> residue mod P."""
    fr = Fraction(fr)
    return fr.numerator % P * inv(fr.denominator) % P


# ---------------- scalars (exact) ----------------

def lamG_exact(m, w):
    """lamG m w as a Fraction (Lean: Gen/Defs.lean)."""
    if len(w) == 0:
        return Fraction(1, factorial(m))
    head, tail = w[0], w[1:]
    if head == 'A':
        return lamG_exact(m, tail) / (len(tail) + m + 1)
    return lamG_exact(m, tail)


def lam_exact(w):
    """lam w (Lean: RKBound/Defs.lean): lam [] = 1, lam (A::w) = lam w / (|w|+2)."""
    if len(w) == 0:
        return Fraction(1)
    head, tail = w[0], w[1:]
    if head == 'A':
        return lam_exact(tail) / (len(tail) + 2)
    return lam_exact(tail)


def catMom_exact(n, k):
    return Fraction(factorial(k), factorial(n + k + 1))


def lamG(m, w):
    return fmod(lamG_exact(m, w))


def catMom(n, k):
    return fmod(catMom_exact(n, k))


def words(maxlen):
    """All words (strings over 'A','C') of length <= maxlen, shortest first."""
    out = ['']
    for L in range(1, maxlen + 1):
        out += [''.join(t) for t in product('AC', repeat=L)]
    return out


def gord_words(p):
    """Words w with |w| + 2 <= p (the conditions of GOrd m n p ...)."""
    if p < 2:
        return []
    return words(p - 2)


# ---------------- vectors mod P ----------------

class Data:
    """Random data on L indices."""

    def __init__(self, L, rng):
        self.L = L
        self.a = [[rng.randrange(P) for _ in range(L)] for _ in range(L)]
        self.c = [rng.randrange(P) for _ in range(L)]
        self.d = [rng.randrange(P) for _ in range(L)]
        self.b = [rng.randrange(P) for _ in range(L)]


def rvec(L, rng):
    return [rng.randrange(P) for _ in range(L)]


def mulA(a, v):
    L = len(v)
    return [sum(a[i][j] * v[j] for j in range(i)) % P for i in range(L)]


def mulCv(c, v):
    return [c[i] * v[i] % P for i in range(len(v))]


def nodes(a, L):
    return mulA(a, [1] * L)


def mulC(a, v):
    return mulCv(nodes(a, len(v)), v)


def act(a, w, v):
    """RKBound/Defs.lean act (C acts by nodes a)."""
    if w == '':
        return list(v)
    if w[0] == 'A':
        return mulA(a, act(a, w[1:], v))
    return mulC(a, act(a, w[1:], v))


def wvec(a, w, L):
    return act(a, w, nodes(a, L))


def actG(a, c, w, v):
    if w == '':
        return list(v)
    if w[0] == 'A':
        return mulA(a, actG(a, c, w[1:], v))
    return mulCv(c, actG(a, c, w[1:], v))


def actG_all(a, c, ws, v):
    """dict w -> actG a c w v for all words in ws (closed under taking tails)."""
    out = {'': list(v)}
    for w in sorted(ws, key=len):
        if w in out:
            continue
        t = out[w[1:]] if w[1:] in out else actG(a, c, w[1:], v)
        out[w] = mulA(a, t) if w[0] == 'A' else mulCv(c, t)
    return out


def peelB(a, s, x):
    L = len(x)
    assert s <= L
    return [sum(x[i] * a[i][j] for i in range(s) if j < i) % P for j in range(L)]


def lactG(a, c, N, w, x):
    if w == '':
        return list(x)
    if w[0] == 'A':
        return lactG(a, c, N, w[1:], peelB(a, N, x))
    return lactG(a, c, N, w[1:], mulCv(c, x))


def dot(s, b, v):
    assert s <= len(b) and s <= len(v)
    return sum(b[i] * v[i] for i in range(s)) % P


def add(u, v):
    return [(x + y) % P for x, y in zip(u, v)]


def sub(u, v):
    return [(x - y) % P for x, y in zip(u, v)]


def smul(z, v):
    return [z * x % P for x in v]


def iterA(a, t, v):
    for _ in range(t):
        v = mulA(a, v)
    return v


def shV(k, v, L=None):
    """shV k v i = v (i+k); only indices with i+k < len(v) are available."""
    return [v[i + k] for i in range(len(v) - k)]


def shT(k, a):
    L = len(a)
    return [[a[i + k][j + k] for j in range(L - k)] for i in range(L - k)]


def weightB(c, n, b):
    i1 = inv(n + 1)
    return [b[i] * (1 - c[i]) % P * i1 % P for i in range(len(b))]


def scaleD(c, m, d):
    i1 = inv(m + 1)
    return [c[i] * d[i] % P * i1 % P for i in range(len(d))]


def bPow(a, N, b, l):
    x = list(b)
    for j in range(l):
        x = peelB(a, tsub(N, j), x)
    return x


def genC(a, L):
    return shV(1, nodes(a, L))


def cut(s, b):
    return [b[i] if i < s else 0 for i in range(len(b))]


def wA(t):
    return 'A' * t


def wC(j):
    return 'C' * j


def deltaV(a, c, m, d):
    return sub(mulCv(c, d), smul((m + 1) % P, mulA(a, d)))


def epsV(a, c, m, d):
    return sub(actG(a, c, 'CA', d), smul((m + 2) % P, actG(a, c, 'AA', d)))


def betaRow(a, c, N, n, b):
    return sub(sub(lactG(a, c, N, 'A', b), lactG(a, c, N, 'AC', b)),
               smul((n + 2) % P, lactG(a, c, N, 'AA', b)))


def gammaRow(a, c, N, n, b):
    return sub(sub(b, lactG(a, c, N, 'C', b)), smul((n + 1) % P, lactG(a, c, N, 'A', b)))


def U1q(a, c, N, b, i):
    return lactG(a, c, N, 'A' + wC(i), b)


def U1r(a, c, N, n, b, t):
    return lactG(a, c, N, wA(t), betaRow(a, c, N, n, b))


def V1q(a, c, d, j):
    return actG(a, c, wC(j), d)


def V1r(a, c, m, d, t):
    return actG(a, c, wA(t), deltaV(a, c, m, d))


def U2q(a, c, N, b, i):
    return lactG(a, c, N, wC(i), b)


def U2r(a, c, N, n, b, t):
    return lactG(a, c, N, wA(t), gammaRow(a, c, N, n, b))


def V2q(a, c, d, j):
    return actG(a, c, wC(j) + 'A', d)


def V2r(a, c, m, d, t):
    return actG(a, c, wA(t), epsV(a, c, m, d))


def V3q(a, c, d, j):
    return actG(a, c, wC(j + 1), d)


def V3r(a, c, m, d, t):
    if t == 0:
        return mulCv(c, deltaV(a, c, m, d))
    return actG(a, c, wA(t + 1), deltaV(a, c, m, d))


def piv3(t):
    return 0 if t == 0 else t + 1


def q43(p):
    return tsub(p, 1) // 2


def r43(N, p):
    return tsub(N + 1, q43(p)) // 2


def e43(N, p):
    return tsub(2 * r43(N, p) + 3, p)


def u(n):
    x = 5
    for k in range(n):
        x = (4 * x + 2 * k + 3) // 3
    return x


# ---------------- GOrd residuals ----------------

def gord_residuals(m, n, p, N, c, d, a, b):
    """dict w -> dot N b (actG a c w d) - lamG m w * catMom n (|w| + m), for |w|+2 <= p."""
    ws = gord_words(p)
    vecs = actG_all(a, c, ws, d)
    return {w: (dot(N, b, vecs[w]) - lamG(m, w) * catMom(n, len(w) + m)) % P for w in ws}


# ---------------- linear algebra mod P ----------------

def rank_mod(rows):
    """Rank of a list of rows (lists of ints) mod P."""
    M = [list(r) for r in rows]
    if not M:
        return 0
    ncol = len(M[0])
    rk = 0
    for col in range(ncol):
        piv = None
        for i in range(rk, len(M)):
            if M[i][col] % P:
                piv = i
                break
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        iv = inv(M[rk][col])
        M[rk] = [x * iv % P for x in M[rk]]
        for i in range(len(M)):
            if i != rk and M[i][col] % P:
                f = M[i][col]
                M[i] = [(x - f * y) % P for x, y in zip(M[i], M[rk])]
        rk += 1
        if rk == len(M):
            break
    return rk


def solve_mod(A, rhs):
    """One solution x of A x = rhs (mod P) or None; A list of rows. Free variables random."""
    nr = len(A)
    nc = len(A[0]) if nr else 0
    M = [list(A[i]) + [rhs[i] % P] for i in range(nr)]
    pivcols = []
    rk = 0
    for col in range(nc):
        piv = None
        for i in range(rk, nr):
            if M[i][col] % P:
                piv = i
                break
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        iv = inv(M[rk][col])
        M[rk] = [x * iv % P for x in M[rk]]
        for i in range(nr):
            if i != rk and M[i][col] % P:
                f = M[i][col]
                M[i] = [(x - f * y) % P for x, y in zip(M[i], M[rk])]
        pivcols.append(col)
        rk += 1
    for i in range(rk, nr):
        if M[i][nc] % P:
            return None
    x = [random.randrange(P) for _ in range(nc)]
    for col in pivcols:
        x[col] = 0
    for i, col in enumerate(pivcols):
        s = M[i][nc]
        for j in range(nc):
            if j not in pivcols:
                s -= M[i][j] * x[j]
        x[col] = s % P
    return x


def in_span(samples_hyp, samples_concl):
    """samples_hyp: list (over samples) of lists (hypothesis residuals); samples_concl: list of
    conclusion residuals. True iff the conclusion column lies in the span of the hypothesis
    columns together with nothing else (constant coefficients)."""
    if not samples_hyp or not samples_hyp[0]:
        return all(x % P == 0 for x in samples_concl)
    r1 = rank_mod(samples_hyp)
    r2 = rank_mod([h + [cc] for h, cc in zip(samples_hyp, samples_concl)])
    return r1 == r2


# ---------------- GOrd data by a linear solve for b ----------------

def gord_point(m, n, p, N, L, rng, c=None, d=None, a=None, bfix=None):
    """Random (c, d, a) (or the given ones) and b solving GOrd m n p N c d a b, with b(i) for
    i >= N random (unused by GOrd). bfix: dict index -> forced value of b. Returns
    (c, d, a, b) or None if the linear system has no solution."""
    a = a if a is not None else [[rng.randrange(P) for _ in range(L)] for _ in range(L)]
    c = c if c is not None else rvec(L, rng)
    d = d if d is not None else rvec(L, rng)
    ws = gord_words(p)
    vecs = actG_all(a, c, ws, d)
    bfix = bfix or {}
    free = [i for i in range(N) if i not in bfix]
    rows, rhs = [], []
    for w in ws:
        rows.append([vecs[w][i] for i in free])
        r = lamG(m, w) * catMom(n, len(w) + m) - sum(bfix[i] * vecs[w][i] for i in bfix if i < N)
        rhs.append(r % P)
    if not free:
        if all(x % P == 0 for x in rhs):
            sol = []
        else:
            return None
    else:
        sol = solve_mod(rows, rhs)
        if sol is None:
            return None
    b = rvec(L, rng)
    for i, v in bfix.items():
        b[i] = v % P
    for i, v in zip(free, sol):
        b[i] = v
    assert all(x == 0 for x in gord_residuals(m, n, p, N, c, d, a, b).values())
    return c, d, a, b


# ---------------- numpy rank mod P ----------------

def rank_np(rows):
    import numpy as np
    M = np.array(rows, dtype=np.int64) % P
    if M.size == 0:
        return 0
    nr, nc = M.shape
    rk = 0
    for col in range(nc):
        nz = np.nonzero(M[rk:, col])[0]
        if nz.size == 0:
            continue
        piv = rk + nz[0]
        if piv != rk:
            M[[rk, piv]] = M[[piv, rk]]
        iv = inv(int(M[rk, col]))
        M[rk] = (M[rk] * iv) % P
        f = M[:, col].copy()
        f[rk] = 0
        nzr = np.nonzero(f)[0]
        if nzr.size:
            M[nzr] = (M[nzr] - (f[nzr, None] * M[rk][None, :]) % P) % P
        rk += 1
        if rk == nr:
            break
    return rk


def span_test(H, cols):
    """H: list of sample rows (hypothesis residuals); cols: dict name -> list (one value per
    sample). Returns list of names whose column is NOT in the column span of H."""
    import numpy as np
    bad = []
    if not H or not H[0]:
        for k, v in cols.items():
            if any(x % P for x in v):
                bad.append(k)
        return bad
    r0 = rank_np(H)
    for k, v in cols.items():
        if all(x % P == 0 for x in v):
            continue
        r1 = rank_np([h + [x] for h, x in zip(H, v)])
        if r1 != r0:
            bad.append(k)
    return bad
