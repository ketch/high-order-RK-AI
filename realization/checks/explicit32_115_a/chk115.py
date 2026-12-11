#!/usr/bin/env python3
"""Independent check of an explicit Runge-Kutta tableau (checker A, explicit32_115).

Usage: python chk115.py METHOD_FILE MFULL NRAND_LO NRAND_HI SEED [PERTURB]

  METHOD_FILE  lines "a i j value" and "b i value" (1-based), "#" comments
  MFULL        all rooted trees through this order are tested
  NRAND_LO     random trees per order for orders MFULL+1 .. 24
  NRAND_HI     random trees per order for orders 25 .. 33
  SEED         seed of the random tree generator
  PERTURB      optional control, "a,i,j,delta" or "b,i,delta": add delta (a decimal string,
               taken exactly) to that coefficient before testing; "round,k": round every
               coefficient to k significant digits before testing

All order conditions are evaluated EXACTLY for the decimal tableau as written in the file:
every coefficient is read as an exact rational (fractions.Fraction), the tableau is scaled by the
common denominator D to integers, and the elementary weights are computed in integer arithmetic
(python-flint fmpz / fmpz_mat). For a tree t with n vertices, the integer vector Y(t) has scale
D^(n-1) and Phi(t) has scale D^n, so the relative defect |gamma(t) Phi(t) - 1| is an exact rational.
Elementary weights use c = A 1 (the leaves are A applied to the vector of ones).
"""
import sys, random, time, math
from fractions import Fraction
from flint import fmpz, fmpz_mat
import mpmath

mpmath.mp.prec = 80


def log(*a):
    print(*a, flush=True)


# ---------------------------------------------------------------- parse
def parse(fn):
    A = {}
    B = {}
    for ln in open(fn):
        s = ln.split()
        if not s or s[0].startswith('#'):
            continue
        if s[0] == 'a':
            assert len(s) == 4, ln
            i, j = int(s[1]), int(s[2])
            assert (i, j) not in A, ('duplicate', i, j)
            A[(i, j)] = Fraction(s[3])
        elif s[0] == 'b':
            assert len(s) == 3, ln
            i = int(s[1])
            assert i not in B, ('duplicate b', i)
            B[i] = Fraction(s[2])
        else:
            raise ValueError('unexpected line: ' + ln[:80])
    return A, B


def structure(A, B):
    s = max(max(i for i, j in A), max(B))
    log('stages s =', s)
    assert sorted(B) == list(range(1, s + 1)), 'b must have entries 1..s'
    bad = [(i, j) for (i, j) in A if not (1 <= j < i <= s)]
    log('entries a_ij with j >= i or out of range:', len(bad), bad[:5])
    assert not bad, 'A is not strictly lower triangular'
    a = [[Fraction(0)] * s for _ in range(s)]
    for (i, j), v in A.items():
        a[i - 1][j - 1] = v
    b = [B[i + 1] for i in range(s)]
    nz = sum(1 for i in range(s) for j in range(i) if a[i][j] != 0)
    log('nonzero a_ij (j<i):', nz, 'of', s * (s - 1) // 2, '; exact zeros listed in file:',
        sum(1 for v in A.values() if v == 0))
    c = [sum(r) for r in a]
    log('c range: [%.6g, %.6g]' % (float(min(c)), float(max(c))))
    log('max |a_ij| = %.4g, max |b_i| = %.4g, min |b_i| = %.4g, zero b_i: %d' % (
        max(float(abs(v)) for v in A.values()), max(float(abs(v)) for v in b),
        min(float(abs(v)) for v in b), sum(1 for v in b if v == 0)))
    # DJ-reducibility: stages that do not feed (directly or through other stages) a stage with b_j != 0
    ess = set(j for j in range(s) if b[j] != 0)
    changed = True
    while changed:
        changed = False
        for i in list(ess):
            for j in range(i):
                if a[i][j] != 0 and j not in ess:
                    ess.add(j)
                    changed = True
    log('DJ-reducible (inessential) stages:', sorted(set(range(s)) - ess))
    # stages with identical rows of A
    rows = {}
    for i in range(s):
        rows.setdefault(tuple(a[i]), []).append(i + 1)
    log('identical rows of A (exact):', [v for v in rows.values() if len(v) > 1])
    # S-reducibility (Hundsdorfer-Spijker / Butcher): coarsest partition such that for all classes
    # I, J the sum over j in J of a_ij is the same for every i in I. Numerical equality: relative
    # tolerance 1e-40.
    tol = Fraction(1, 10 ** 40)

    def close(x, y):
        return abs(x - y) <= tol * (1 + abs(x) + abs(y))
    cls = [list(range(s))]
    while True:
        new = []
        for C in cls:
            groups = []
            for i in C:
                sig = [sum(a[i][j] for j in D) for D in cls]
                for g in groups:
                    if all(close(x, y) for x, y in zip(g[0], sig)):
                        g[1].append(i)
                        break
                else:
                    groups.append((sig, [i]))
            new.extend(g[1] for g in groups)
        if len(new) == len(cls):
            break
        cls = new
    log('S-reducibility: coarsest partition has %d classes; classes with >1 stage: %s' % (
        len(cls), [[i + 1 for i in C] for C in cls if len(C) > 1]))
    cs = sorted(c)
    gaps = [cs[k + 1] - cs[k] for k in range(s - 1)]
    log('min gap between sorted c values: %.4g' % float(min(gaps)))
    near = [(i + 1, k + 1, float(c[i])) for i in range(s) for k in range(i + 1, s)
            if abs(c[i] - c[k]) < Fraction(1, 10 ** 20)]
    log('pairs of stages with |c_i - c_k| < 1e-20 (i, k, c):', near)
    for i, k, _ in near:
        d = max(abs(a[i - 1][j] - a[k - 1][j]) for j in range(s))
        log('   rows %d and %d of A differ by up to %.4g in some entry' % (i, k, float(d)))
    dup_c = {}
    for i in range(s):
        dup_c.setdefault(c[i], []).append(i + 1)
    log('stages with exactly equal c:', [v for v in dup_c.values() if len(v) > 1])
    log('sum b - 1 = %.4g' % float(sum(b) - 1))
    return s, a, b


# ---------------------------------------------------------------- trees
# A canonical tree is a sorted tuple of canonical child trees; () is the single vertex.
def order(t):
    return 1 + sum(order(u) for u in t)


def gamma(t):
    n = 1
    g = 1
    for u in t:
        o, gu = og(u)
        n += o
        g *= gu
    return n * g


_ogc = {}


def og(t):
    r = _ogc.get(t)
    if r is None:
        n = 1
        g = 1
        for u in t:
            o, gu = og(u)
            n += o
            g *= gu
        r = (n, n * g)
        if n <= 14:
            _ogc[t] = r
    return r


def all_trees(m):
    """by[n] = list of canonical trees with n vertices, n = 1..m (multisets of smaller trees)."""
    by = {1: [()]}
    flat = [(1, ())]  # all trees in a fixed global order with their orders

    for n in range(2, m + 1):
        res = []
        N = len(flat)

        def gen(rem, maxidx, acc):
            if rem == 0:
                res.append(tuple(sorted(acc)))
                return
            for k in range(maxidx, -1, -1):
                o, u = flat[k]
                if o <= rem:
                    acc.append(u)
                    gen(rem - o, k, acc)
                    acc.pop()
        gen(n - 1, N - 1, [])
        res = sorted(set(res))
        by[n] = res
        flat.extend((n, t) for t in res)
    return by


A000081 = [0, 1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842, 4766, 12486, 32973, 87811, 235381]


def tree_counts(N):
    """t[n] = number of rooted unlabeled trees with n vertices (A000081), exact."""
    t = [0, 1]
    for n in range(1, N):
        s = 0
        for k in range(1, n + 1):
            s += sum(d * t[d] for d in range(1, k + 1) if k % d == 0) * t[n - k + 1]
        t.append(s // n)
    return t


TC = tree_counts(40)
assert TC[:len(A000081)] == A000081


def ranrut(n, rng):
    """Uniformly random unlabeled rooted tree with n vertices (Nijenhuis-Wilf RANRUT)."""
    if n == 1:
        return ()
    if n == 2:
        return ((),)
    # choose (j, d) with probability d t_d t_{n-jd} / ((n-1) t_n)
    target = rng.randrange((n - 1) * TC[n])
    acc = 0
    for d in range(1, n):
        for j in range(1, (n - 1) // d + 1):
            acc += d * TC[d] * TC[n - j * d]
            if target < acc:
                t1 = ranrut(n - j * d, rng)
                t2 = ranrut(d, rng)
                return tuple(sorted(t1 + (t2,) * j))
    raise RuntimeError('ranrut weights')


def from_parents(par):
    """par[k] = parent of vertex k (k >= 1), vertex 0 = root -> canonical tree."""
    n = len(par)
    ch = [[] for _ in range(n)]
    for k in range(1, n):
        ch[par[k]].append(k)

    def canon(v):
        return tuple(sorted(canon(w) for w in ch[v]))
    return canon(0)


def recursive_tree(n, rng):
    return from_parents([None] + [rng.randrange(k) for k in range(1, n)])


def deep_tree(n, rng, w=3):
    return from_parents([None] + [max(0, k - 1 - rng.randrange(min(w, k))) for k in range(1, n)])


def chain(n):
    t = ()
    for _ in range(n - 1):
        t = (t,)
    return t


def bush(n):
    return ((),) * (n - 1)


def special_trees(n):
    out = [chain(n), bush(n)]
    # root with one leaf child and a chain; root with leaves and a chain on top of a bush
    if n >= 3:
        out.append(tuple(sorted(((), chain(n - 2)))))
        out.append((bush(n - 1),))
        h = (n - 1) // 2
        if h >= 1:  # root with two chains of h and n-1-h vertices
            out.append(tuple(sorted((chain(h), chain(n - 1 - h)))))
    return [t for t in dict.fromkeys(out) if order(t) == n]


# ---------------------------------------------------------------- evaluation
class Evaluator:
    def __init__(self, a, b):
        s = len(b)
        self.s = s
        den = 1
        for r in a:
            for v in r:
                den = math.lcm(den, v.denominator)
        for v in b:
            den = math.lcm(den, v.denominator)
        self.D = den
        log('common denominator D: %d decimal digits' % len(str(den)))
        self.A = fmpz_mat(s, s, [int(v * den) for r in a for v in r])
        self.bm = fmpz_mat(1, s, [int(v * den) for v in b])
        self.cache = {}  # AY(t) for small t

    def AY(self, t, memo):
        """integer vector A Y(t) (scale D^order(t)), as a list of fmpz."""
        r = self.cache.get(t)
        if r is not None:
            return r
        r = memo.get(t)
        if r is not None:
            return r
        Y = self.Y(t, memo)
        M = self.A * fmpz_mat(self.s, 1, Y)
        r = [M[i, 0] for i in range(self.s)]
        if og(t)[0] <= self.cache_order:
            self.cache[t] = r
        else:
            memo[t] = r
        return r

    def Y(self, t, memo):
        s = self.s
        if t == ():
            return [fmpz(1)] * s
        Y = None
        for u in t:
            v = self.AY(u, memo)
            Y = list(v) if Y is None else [x * y for x, y in zip(Y, v)]
        return Y

    def rel_defect(self, n, g, phi_int):
        """|gamma Phi - 1| exactly, returned as an mpf (80 bits)."""
        Dn = self.D ** n
        num = abs(g * int(phi_int) - Dn)
        if num == 0:
            return mpmath.mpf(0)
        return mpmath.mpf(num) / mpmath.mpf(Dn)

    def phi(self, Y):
        return (self.bm * fmpz_mat(self.s, 1, Y))[0, 0]


def fmt(x):
    return '0' if x == 0 else mpmath.nstr(x, 3)


def main():
    fn = sys.argv[1]
    mfull = int(sys.argv[2])
    nlo, nhi = int(sys.argv[3]), int(sys.argv[4])
    seed = int(sys.argv[5])
    pert = sys.argv[6] if len(sys.argv) > 6 else None
    log('file:', fn)
    log('MFULL=%d NRAND_LO=%d NRAND_HI=%d SEED=%d PERTURB=%s' % (mfull, nlo, nhi, seed, pert))
    A, B = parse(fn)
    if pert:
        p = pert.split(',')
        if p[0] == 'round':
            # control: round every coefficient to p[1] significant digits
            nd = int(p[1])
            def rnd(x):
                if x == 0:
                    return x
                from decimal import Decimal, Context
                return Fraction(Context(prec=nd).divide(Decimal(x.numerator), Decimal(x.denominator)))
            A = {k: rnd(v) for k, v in A.items()}
            B = {k: rnd(v) for k, v in B.items()}
            log('control: every coefficient rounded to %d significant digits' % nd)
        elif p[0] == 'a':
            k = (int(p[1]), int(p[2]))
            log('control: a%s = %.6g  +  %s' % (k, float(A.get(k, 0)), p[3]))
            A[k] = A.get(k, Fraction(0)) + Fraction(p[3])
        else:
            k = int(p[1])
            log('control: b%d = %.6g  +  %s' % (k, float(B[k]), p[2]))
            B[k] = B[k] + Fraction(p[2])
    s, a, b = structure(A, B)
    ev = Evaluator(a, b)
    ev.cache_order = min(mfull - 1, 11)
    t0 = time.time()

    # ---- all trees through order mfull, batched by order
    by = all_trees(mfull)
    for n in range(1, mfull + 1):
        assert len(by[n]) == A000081[n], (n, len(by[n]))
    log('\nall rooted trees through order %d: counts %s (match A000081)' % (
        mfull, [len(by[n]) for n in range(1, mfull + 1)]))
    AYfull = {}
    log('%5s %7s %12s %12s  %s' % ('order', 'trees', 'max rel def', 'median', 'argmax'))
    summary = {}
    CH = 2000  # trees per batch (memory)
    for n in range(1, mfull + 1):
        trees = by[n]
        N = len(trees)
        defs = []
        for c0 in range(0, N, CH):
            chunk = trees[c0:c0 + CH]
            cols = []
            for t in chunk:
                if t == ():
                    cols.append([fmpz(1)] * s)
                    continue
                Y = None
                for u in t:
                    v = AYfull[u]
                    Y = list(v) if Y is None else [x * y for x, y in zip(Y, v)]
                cols.append(Y)
            M = len(chunk)
            Ym = fmpz_mat(s, M, [cols[k][i] for i in range(s) for k in range(M)])
            del cols
            P = ev.bm * Ym
            defs.extend(ev.rel_defect(n, og(t)[1], P[0, k]) for k, t in enumerate(chunk))
            if n < mfull:
                AYm = ev.A * Ym
                for k, t in enumerate(chunk):
                    AYfull[t] = [AYm[i, k] for i in range(s)]
                    if n <= ev.cache_order:
                        ev.cache[t] = AYfull[t]
                del AYm
            del Ym
        k = max(range(N), key=lambda k: defs[k])
        med = sorted(defs)[N // 2]
        summary[n] = (N, defs[k], med)
        log('%5d %7d %12s %12s  %s   (%.0f s)' % (n, N, fmt(defs[k]), fmt(med),
                                               str(trees[k])[:60], time.time() - t0))
    AYfull = None

    # ---- random trees, orders mfull+1 .. 33
    rng = random.Random(seed)
    log('\nrandom trees: per order NRAND_LO (to 24) or NRAND_HI (25-33), mix: RANRUT (uniform) 60%,'
        ' random recursive 20%, random deep 20%, plus chain, bush and three other fixed shapes')
    log('%5s %7s %12s %12s %12s  %s' % ('order', 'trees', 'max rel def', 'median', 'min', 'argmax (chain/bush defects)'))
    for n in range(mfull + 1, 34):
        K = nlo if n <= 24 else nhi
        trees = list(special_trees(n))
        seen = set(trees)
        tries = 0
        while len(trees) < K + len(special_trees(n)) and tries < 20 * K:
            tries += 1
            u = rng.random()
            if u < 0.6:
                t = ranrut(n, rng)
            elif u < 0.8:
                t = recursive_tree(n, rng)
            else:
                t = deep_tree(n, rng)
            assert order(t) == n
            if t not in seen:
                seen.add(t)
                trees.append(t)
        defs = []
        for t in trees:
            memo = {}
            Y = ev.Y(t, memo)
            defs.append(ev.rel_defect(n, gamma(t), ev.phi(Y)))
        k = max(range(len(trees)), key=lambda k: defs[k])
        sd = sorted(defs)
        log('%5d %7d %12s %12s %12s  %s  (chain %s, bush %s)   (%.0f s)' % (
            n, len(trees), fmt(defs[k]), fmt(sd[len(sd) // 2]), fmt(sd[0]),
            'tree#%d' % k, fmt(defs[0]), fmt(defs[1]), time.time() - t0))
        if n == 33:
            big = sum(1 for d in defs if d > mpmath.mpf('1e-30'))
            log('order 33: %d of %d trees have relative defect > 1e-30' % (big, len(defs)))
    log('done, %.0f s' % (time.time() - t0))


if __name__ == '__main__':
    main()
