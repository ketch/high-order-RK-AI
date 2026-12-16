"""Independent check of the numbers drawn in the figures f04, f06, f08, f09, f10.

    python3 check_structure.py NAME ...        names as in common.METHODS; "FILE:STAGES:ORDER" for other tableau files

Nothing of the algorithms of rkstruct.py is used. This program has its own reader of the files; the coefficients of the classical methods
(orders 4, 5, 6, 8), which are not in files, are taken from rkstruct.py and tested here by the order conditions.
Arithmetic: integers x that stand for x/2**BITS, BITS = 440 (132 digits). Coefficients: as many digits as the files have.

Method.
  Words.  A random word of length k is a product of k random linear forms (a A + b C) applied to 1; its polynomial q t^k follows from the
          same product with J and t. x - q c^k is a random defect. NS random defects of every length are added to the space of the
          shorter ones. If the dimension grows by less than NS - 2, the random defects span F_k with probability one.
  Forests. The same with random sums of products (tree)(forest); tree = A (forest). This gives the spaces T_k of all rooted trees.
  Ranks.  Gram-Schmidt orthogonalization (twice) with the largest remaining vector first. rkstruct.py uses Gaussian elimination by stages.
  Pivots. Stage i is a pivot of F_k if row i of an orthonormal basis is not a combination of the rows before (Gram-Schmidt on rows).
  Rows.   The spaces for the rows b w(A,C) are computed directly with rows from the left (rkstruct.py uses the reflected tableau).
  Own orders. The method is applied to random polynomial differential equations in three variables with power series in h. The order of
          stage i is the last power of h at which the stage value agrees with the solution at c_i h.
Zero or not. Every decision compares a relative size with the threshold; the smallest number counted as nonzero and the largest one counted as
zero are recorded, and the program stops with an error if their quotient is below MINGAP.
"""
import json
import random
import sys
import time

import numpy as np

BITS = 440
ONE = 1 << BITS
MINGAP = 1e12
NS = 13


def f2(x):
    """log10 of a fixed-point number."""
    x = abs(int(x))
    return -999.0 if x == 0 else (x.bit_length() - 53 - BITS) * 0.30102999566398 + np.log10((x >> (x.bit_length() - 53)) if x.bit_length() > 53 else float(x) * 2.0 ** (53 - x.bit_length()))


def dec(t):
    """Decimal string or quotient of integers to fixed point."""
    if "/" in t:
        n, d = t.split("/")
        return (int(n) << BITS) // int(d)
    t = t.lower()
    m, e = t.split("e") if "e" in t else (t, "0")
    i, f = m.split(".") if "." in m else (m, "")
    n, e = int(i + f), int(e) - len(f)
    return n * 10 ** e << BITS if e >= 0 else (n << BITS) // 10 ** -e


def load(path, s):
    A, b = np.zeros((s, s), dtype=object), np.zeros(s, dtype=object)
    rows = [l.split() for l in open(path) if l.strip() and not l.startswith("#")]
    if rows[0][0] in "abc":
        for t in rows:
            if t[0] == "a":
                A[int(t[1]) - 1, int(t[2]) - 1] = dec(t[3])
            elif t[0] == "b":
                b[int(t[1]) - 1] = dec(t[2])
    elif len(rows[0]) == 9:  # Stepanov's method: c, b, A by rows; integer coefficients of 8 basis numbers and a denominator
        from mpmath import mp, mpf, sqrt, floor
        mp.dps = 160
        u, v = sqrt(mpf(7)), sqrt(mpf(3))
        x, y = sqrt(mpf(1) / 3 + 2 * u / 21), sqrt(mpf(1) / 3 - 2 * u / 21)
        base = (1, v, u, u * v, x, y, u * x, u * y)
        z = iter([int(floor(sum(int(n) * q for n, q in zip(t, base)) / int(t[8]) * mpf(2) ** BITS)) for t in rows[s:]])
        for i in range(s):
            b[i] = next(z)
        for i in range(s):
            for j in range(i):
                A[i, j] = next(z)
    else:  # one number per line: strict lower part of A by rows, then b
        z = iter([dec(t[0]) for t in rows])
        for i in range(s):
            for j in range(i):
                A[i, j] = next(z)
        for i in range(s):
            b[i] = next(z)
        assert next(z, None) is None
    return A, b


class Gap:
    """Smallest number counted as nonzero and largest number counted as zero (log10)."""

    def __init__(self, what):
        self.what, self.small, self.large = what, 0.0, -999.0

    def test(self, x, tol):
        if x > tol:
            self.small = min(self.small, x)
        else:
            self.large = max(self.large, x)
        return x > tol

    def check(self):
        assert self.small - self.large > np.log10(MINGAP), f"NO GAP: {self.what}: nonzero >= 1e{self.small:.1f}, zero <= 1e{self.large:.1f}"
        return f"{self.what} 1e{self.small:.0f}/1e{self.large:.0f}"


from math import isqrt


def norm(v):
    return isqrt(int(v.dot(v)))


def unit(v):
    n = norm(v)
    return (v << BITS) // n if n else v


def project(Q, V):
    """Columns of V minus their orthogonal projections on the span of the orthonormal columns of Q, twice."""
    if Q.shape[1]:
        for _ in range(2):
            V = V - (Q.dot(Q.T.dot(V) >> BITS) >> BITS)
    return V


def extend(Q, V, tol, gap):
    """Orthonormal basis of span(Q) + span(V); the columns of V have length 1."""
    V = project(Q, V)
    while V.shape[1]:
        n = [norm(V[:, k]) for k in range(V.shape[1])]
        k = max(range(len(n)), key=n.__getitem__)
        if not gap.test(f2(n[k]), tol):
            break
        q = unit(project(Q, unit(V[:, k])[:, None])[:, 0])[:, None]
        Q = np.concatenate([Q, q], axis=1)
        V = np.delete(V, k, axis=1)
        V = project(q, V)
    return Q


def pivots(Q, tol, gap):
    """Stages whose row of Q is not a combination of the earlier rows."""
    out, B = [], np.zeros((Q.shape[1], 0), dtype=object)
    for i in range(Q.shape[0]):
        if B.shape[1] == Q.shape[1]:
            break
        v = project(B, Q[i][:, None])
        if gap.test(f2(norm(v[:, 0])), tol):
            B = np.concatenate([B, unit(project(B, unit(v[:, 0])[:, None])[:, 0])[:, None]], axis=1)
            out.append(i)
    assert B.shape[1] == Q.shape[1]
    return out


class Tab:
    def __init__(self, A, b, p, seed=11):
        self.A, self.b, self.p, self.s = A, b, p, len(b)
        self.c = A.sum(axis=1)
        self.rnd = random.Random(seed)

    def r(self):
        return self.rnd.choice((-1, 1)) * self.rnd.randrange(ONE // 4, ONE)

    def spaces(self, kmax, rows=False, trees=False, tol=-28.0):
        """Dimensions, pivots of the defect spaces and of the spaces with the polynomials, k = 0..kmax.

        Stops at the first k without a clear gap. Returns the results before it, and the last k."""
        s, rnd = self.s, self.rnd
        gap, gpiv = Gap("rank"), Gap("pivots")
        if rows:  # rows from the left, weight polynomials in u = 1 - t:  b w  has the polynomial w(J, u) 1 with J = integral from 0 in u
            start, node, op = self.b.copy(), ONE - self.c, lambda X: self.A.T.dot(X) >> BITS
        else:
            start, node, op = np.array([ONE] * s, dtype=object), self.c, lambda X: self.A.dot(X) >> BITS
        Q = np.zeros((s, 0), dtype=object)
        pool = [[(start, ONE)] * 1]  # elements (column, q), polynomial q t^k
        pw = [start]
        out = dict(dim=[0], piv=[[]], epiv=[[0 if not rows else s - 1]])
        E = extend(Q, unit(start)[:, None], tol, gap)
        assert trees is False or not rows
        good = None
        for k in range(1, kmax + 1):
            X = []
            pw.append(pw[-1] * node >> BITS)
            comb = lambda P: self._comb(P)
            for _ in range(NS):
                if not trees:
                    x, q = comb(pool[k - 1])
                    al, be = self.r(), self.r()
                    X.append(((al * op(x) + be * (node * x >> BITS)) >> BITS, (al * q // k + be * q) >> BITS))
                else:
                    v, w = 0 * start, 0
                    for i in range(1, k + 1):  # a tree with i vertices times a forest with k - i
                        (x, q), (y, qq), a = comb(pool[i - 1]), comb(pool[k - i]), self.r()
                        v = v + (a * ((op(x) * y) >> BITS) >> BITS)
                        w += a * ((q * qq // i) >> BITS) >> BITS
                    X.append((v, w))
            D = []
            for j, (x, q) in enumerate(X):
                m = max(norm(x), norm(pw[k] * q >> BITS))
                D.append(((x - (pw[k] * q >> BITS)) << BITS) // m)
                X[j] = ((x << BITS) // m, (q << BITS) // m)
            pool.append(X)
            old = Q.shape[1]
            Q = extend(Q, np.array(D, dtype=object).T, tol, gap)
            out["dim"].append(Q.shape[1])
            few = Q.shape[1] - old >= NS - 1
            if not trees and not few:
                E = extend(Q, np.array([unit(x) for x in pw], dtype=object).T, tol, gap)
                for key, B in (("piv", Q), ("epiv", E)):
                    B = B[::-1] if rows else B
                    out[key].append([s - 1 - i if rows else i for i in pivots(B, tol, gpiv)])
            try:
                assert not few, "many new dimensions: rounding errors were accepted, or NS is too small"
                out["gap"] = [gap.check()] + ([gpiv.check()] if not trees else [])
            except AssertionError:
                for key in ("dim", "piv", "epiv"):
                    del out[key][k:]
                out["gap"] = good
                break
            good = out["gap"]
        return out, len(out["dim"]) - 1

    def _comb(self, P):
        if len(P) == 1:
            return P[0]
        a = [self.r() for _ in P]
        return sum(x * t[0] for x, t in zip(a, P)) >> BITS, sum(x * t[1] for x, t in zip(a, P)) >> BITS

    def ranks(self, tol=-28.0):
        """Rank of the block with rows > m and columns <= m of (A; b), rows scaled to length 1."""
        M = np.concatenate([self.A, self.b[None, :]], axis=0)
        gap, out = Gap("ranks of blocks"), []
        for m in range(1, self.s + 1):
            B = [M[i, :m] for i in range(m, self.s + 1)]
            B = np.array([unit(v) for v in B if norm(v) > ONE // 10 ** 30], dtype=object).T
            out.append(extend(np.zeros((m, 0), dtype=object), B, tol, gap).shape[1])
        return out, gap.check()

    def own(self, tol=-22.0, nsys=2, extra=0):
        """Orders of the stage values and of the result, from power series for random differential equations."""
        d, s, order, gap = 3, self.s, None, Gap("own orders")
        M = np.concatenate([self.A, self.b[None, :]], axis=0)
        end = np.append(self.c, ONE)
        N = self.p + 1 + extra
        mon = [(i, j, k) for i in range(d + 1) for j in range(i, d + 1) for k in range(j, d + 1)]  # index 0 stands for the factor 1
        for q in range(nsys):
            G = np.array([[self.r() for _ in mon] for _ in range(d)], dtype=object)

            def field(Y, n):
                """Coefficients of h^n of f(Y); Y: list over variables (0: the number 1) of arrays (power, stage)."""
                val = []
                for (i, j, k) in mon:
                    if (i, j) not in Y[1] or len(Y[1][i, j]) <= n:
                        P = Y[1].setdefault((i, j), [])
                        P.append(sum(Y[0][i][u] * Y[0][j][n - u] for u in range(n + 1)) >> BITS)
                    val.append(sum(Y[1][i, j][u] * Y[0][k][n - u] for u in range(n + 1)) >> BITS)
                return [sum(G[a][e] * v for e, v in enumerate(val)) >> BITS for a in range(d)]

            y0 = [self.r() for _ in range(d)]
            one, zero = np.array([ONE] * (s + 1), dtype=object), np.array([0] * (s + 1), dtype=object)
            ex = ([[one[:1]] + [zero[:1]] * N] + [[one[:1] * y >> BITS] for y in y0], {})  # exact solution
            U = ([[one] + [zero] * N] + [[one * y >> BITS] for y in y0], {})  # stages 1..s and the result
            res = [None] * (s + 1)
            for n in range(N):
                fe, fu = field(ex, n), field(U, n)
                t = np.array([pow_fix(x, n + 1) for x in end], dtype=object)
                dmax, smax = zero, zero
                for a in range(d):
                    new = fe[a] // (n + 1)
                    ex[0][a + 1].append(new)
                    T = M * fu[a][None, :s] >> BITS
                    V = T.sum(axis=1)
                    U[0][a + 1].append(V)
                    e = t * new[0] >> BITS
                    dmax = np.maximum(dmax, np.abs(V - e))
                    smax = np.maximum(smax, np.maximum(np.abs(T).max(axis=1), np.abs(e)))
                for i in range(s + 1):
                    if res[i] is None and smax[i] and gap.test(f2((int(dmax[i]) << BITS) // int(smax[i])), tol):
                        res[i] = n
            res = [99 if x is None else x for x in res]
            order = res if order is None else [min(u, v) for u, v in zip(order, res)]
        return order, gap.check()


def pow_fix(x, n):
    y = ONE
    for _ in range(n):
        y = y * x >> BITS
    return y


def tableau(spec):
    """Tab, name and (stages, order) for a name of common.METHODS or FILE:STAGES:ORDER (path relative to the root of the repository)."""
    import common
    if ":" in spec:
        f, s, p = spec.split(":")
        return Tab(*load(common.ROOT / f, int(s)), int(p)), None
    kind, p, s, f = common.METHODS[spec]
    if f:
        return Tab(*load(common.ROOT / f, s), p), common.structure(spec)
    rows, w = common.rkstruct._classical(spec)
    A = np.zeros((s, s), dtype=object)
    for i, r in enumerate(rows):
        for j, x in enumerate(r):
            A[i, j] = dec(str(x))
    return Tab(A, np.array([dec(str(x)) for x in w], dtype=object), p), common.structure(spec)


def compare(what, new, old, bad):
    ok = new == old
    if not ok:
        bad.append(what)
        print(f"   DISAGREEMENT {what}\n      here:  {new}\n      cache: {old}")
    return "agrees" if ok else "DIFFERS"


def check(name, tol):
    import common
    T, D = tableau(name)
    t0, p, s, bad = time.time(), T.p, T.s, []
    print(f"{name}: order {p}, {s} stages", flush=True)
    # order 32: the order-33 defect of the result is about 1e-23 relative to its terms (coefficients up to 5e26), below the usual -22;
    # with -30 the gap is 1e-24/1e-117 (2026-12-16)
    order, g = T.own(tol=-30.0 if name == "erk32" else -22.0)
    assert order[-1] == p, order[-1]
    print(f"   order {order[-1]} (conditions of order {p} hold, {p + 1} fails); own orders of the stages: {compare('own orders', order[:-1], D['own_trees'][:-1], bad)}; gap {g}")
    for rows, key in ((False, "F"), (True, "Fh")):
        o, k = T.spaces(p - 1, rows=rows, tol=tol)
        n = min(k + 1, len(D[key]))
        ref = D[key] if not rows else [sorted(s - 1 - i for i in x) for x in D[key]]
        refE = D["E"] if not rows else [sorted(s - 1 - i for i in x) for x in D["Eh"]]
        r = [compare(f"{key} {w}", [sorted(x) for x in o[w][:n]], d[:n], bad) for w, d in (("piv", ref), ("epiv", refE))]
        need = p // 2 if not rows else p - 1 - p // 2
        assert n > need, (name, "middle cut not reached", n, need)
        print(f"   {'rows' if rows else 'columns'}: dimensions and pivots for k <= {n - 1}" + (f" (here up to {k}, cache up to {len(D[key]) - 1}, p-1 = {p - 1})" if n < p else " = p-1")
              + f": {r[0]}; with polynomials: {r[1]}; gaps {', '.join(o['gap'])}")
        if not rows:
            words = o["dim"]
    o, k = T.spaces(p - 1, trees=True, tol=tol)
    n = min(len(words), k + 1)
    print(f"   all rooted trees, k <= {k}: {o['dim']}; gap {o['gap'][0]}\n   {'the same as for words' if o['dim'][:n] == words[:n] else 'DIFFERENT FROM WORDS: ' + str(words)} (k <= {n - 1})")
    f = common.HERE / "cache" / "trees.json"
    J = json.loads(f.read_text()) if f.exists() else {}
    J[name] = dict(file=common.METHODS[name][3], words=words[:n], trees=o["dim"][:n])
    f.write_text(json.dumps(J).replace("]}, ", "]},\n"))
    rk, g = T.ranks(tol if name == 'erk11' else -40.0)
    print(f"   ranks of blocks, m = 1..{s}: {compare('ranks', rk, json.loads((common.HERE / 'cache' / 'ranks.json').read_text())[name]['ranks'], bad)}; gap {g}")
    c, b = [float(x / ONE) for x in T.c], [x / ONE for x in T.b]
    small = [abs(x) for x in b]
    zero = [i for i in range(s) if small[i] < 1e-60]  # genuine weights of 1.8e-33 (order 30) and 1.0e-25 (order 31) occur
    nz, z = min(x for x in small if x >= 1e-60), max([x for x in small if x < 1e-60] + [1e-200])
    assert nz / z > MINGAP
    sign = [0 if i in zero else (1 if b[i] > 0 else -1) for i in range(s)]
    sign0 = [0 if i in D["zero_weights"] else (1 if D["b"][i] > 0 else -1) for i in range(s)]
    err = max(abs(x - y) for x, y in zip(c, D["c"]))
    d = sorted(abs(int(T.c[i] - T.c[j])) / ONE for i in range(s) for j in range(i))
    eq = [x for x in d if x < 1e-25]
    ne = [x for x in d if x >= 1e-25]
    assert not eq or ne[0] / max(eq[-1], 1e-200) > MINGAP
    print(f"   nodes: largest difference from the cache {err:.0e}; pairs of equal nodes: {len(eq)} (<= {max(eq + [0]):.0e}), next distance {ne[0]:.1e}; "
          f"signs of weights: {compare('weights', sign, sign0, bad)} (zero <= {z:.0e}, nonzero >= {nz:.1e})")
    assert err < 1e-12
    print(f"   {'ALL AGREE' if not bad else 'DISAGREEMENTS: ' + ', '.join(bad)}; {time.time() - t0:.0f} s", flush=True)
    return bad


if __name__ == "__main__":
    # Threshold (log10 of a relative size) for the spaces. Order 11: 35 digits only. Orders 30, 31, 33 (coefficients up to 1e28 to 1e38):
    # genuine elements of size about 1e-28 to 1e-30 occur (order 30: F_15; orders 31 and 33: rows), so -28 falls between genuine values
    # and there is no gap; with -40 every gap is at least 1e-32/1e-73 (2026-12-16). Order 32 has a clear gap with -28.
    TOL = {"erk11": -14.0, "erk30": -40.0, "erk31": -40.0, "erk33": -40.0}
    bad = {n: b for n in sys.argv[1:] if (b := check(n, TOL.get(n, -28.0)))}
    print("result:", bad or "no disagreement")
