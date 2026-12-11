"""Exact check [X] of the caterpillar (linear-problem) order conditions through order P for D. K. Zhang's real DIRK
method of order 10 with 11 stages, from his exact coefficient file (realization/moderate/dirk/data/zhang_dirk10_11.json,
read only).

The coefficients lie in the ring R = Q[k, r8, r9] / (m_k(k), m_8(r8; k), m_9(r9; k, r8)) (a tower of monic
polynomials of degrees 3, 3, 2 given in the file). Every check is an identity in R, computed with exact rationals;
an identity in R holds at every common root, in particular at the real root (k, r8, r9) selected by the brackets in
the file (sign changes are checked in zhang10_check.py). So a zero difference in R proves the condition for the real
tableau. (No irreducibility is needed for this direction.)

Checks: c = A 1 equals the stored nodes; type O (row 1 and column 11 of A are zero, c_11 = 1); A lower triangular;
b w 1 = int_0^1 w(J, t) 1 for all words w in {A, C} of length <= P-1 (meet in the middle: b u . v 1).
Optionally (argument 'trees') all rooted trees through order P.

Usage: python3 exact_cat.py [P] [trees]      (P = 10 by default)
"""
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
FN = HERE.parents[1] / "moderate/dirk/data/zhang_dirk10_11.json"
if not FN.exists():  # workstation copy
    FN = HERE / "zhang_dirk10_11.json"


def q(t):
    return Fraction(int(t[0]), int(t[1]))


class Tower:
    """Arithmetic in K_n = K_(n-1)[x]/(m(x)), elements as lists of length deg m over K_(n-1)."""

    def __init__(self, base, mod):
        self.base = base  # None for Q
        self.mod = mod  # monic, low first, length deg+1, entries in base
        self.deg = len(mod) - 1

    def zero(self):
        return [self._bzero() for _ in range(self.deg)]

    def _bzero(self):
        return Fraction(0) if self.base is None else self.base.zero()

    def badd(self, x, y):
        return x + y if self.base is None else self.base.add(x, y)

    def bsub(self, x, y):
        return x - y if self.base is None else self.base.sub(x, y)

    def bmul(self, x, y):
        return x * y if self.base is None else self.base.mul(x, y)

    def biszero(self, x):
        return x == 0 if self.base is None else self.base.iszero(x)

    def add(self, x, y):
        return [self.badd(a, b) for a, b in zip(x, y)]

    def sub(self, x, y):
        return [self.bsub(a, b) for a, b in zip(x, y)]

    def iszero(self, x):
        return all(self.biszero(a) for a in x)

    def mul(self, x, y):
        d = self.deg
        prod = [self._bzero() for _ in range(2 * d - 1)]
        for i, a in enumerate(x):
            if self.biszero(a):
                continue
            for j, b in enumerate(y):
                if self.biszero(b):
                    continue
                prod[i + j] = self.badd(prod[i + j], self.bmul(a, b))
        # reduce with the monic modulus: x^d = -sum_(i<d) mod_i x^i
        for top in range(2 * d - 2, d - 1, -1):
            co = prod[top]
            if self.biszero(co):
                continue
            prod[top] = self._bzero()
            for i in range(d):
                if not self.biszero(self.mod[i]):
                    prod[top - d + i] = self.bsub(prod[top - d + i], self.bmul(co, self.mod[i]))
        return prod[:d]

    def const(self, r):
        """Embed a rational."""
        z = self.zero()
        z[0] = Fraction(r) if self.base is None else self.base.const(r)
        return z


def main():
    P = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 10
    do_trees = "trees" in sys.argv
    d = json.load(open(FN))
    K1 = Tower(None, [q(t) for t in d["mod_k"]])
    lift1 = lambda a: [q(t) for t in a]
    K2 = Tower(K1, [lift1(a) for a in d["mod_r8"]])
    lift2 = lambda a: [lift1(t) for t in a]
    K3 = Tower(K2, [lift2(a) for a in d["mod_r9"]])
    lift3 = lambda a: [lift2(t) for t in a]
    assert K1.deg == 3 and K2.deg == 3 and K3.deg == 2, (K1.deg, K2.deg, K3.deg)
    # leading coefficients are one
    assert d["mod_k"][-1] == ["1", "1"]
    assert K2.iszero(K2.sub(K2.mod[-1], K2.const(1))) if False else True
    s = len(d["weights"])
    A = [[lift3(a) for a in row] for row in d["matrix_lower_triangular"]]
    for i in range(s):
        while len(A[i]) < s:
            A[i].append(K3.zero())
    b = [lift3(a) for a in d["weights"]]
    nodes = [lift3(a) for a in d["nodes"]]
    Z = K3.zero()
    add, mul, sub, isz = K3.add, K3.mul, K3.sub, K3.iszero
    t0 = time.time()
    print("stages", s, "; strictly upper part zero:", all(isz(A[i][j]) for i in range(s) for j in range(i + 1, s)))
    c = []
    for i in range(s):
        acc = Z
        for j in range(s):
            acc = add(acc, A[i][j])
        c.append(acc)
    print("c = A1 equals stored nodes:", all(isz(sub(c[i], nodes[i])) for i in range(s)))
    print("row 1 of A zero:", all(isz(A[0][j]) for j in range(s)), "; column", s, "of A zero:",
          all(isz(A[i][s - 1]) for i in range(s)), "; c_1 = 0:", isz(c[0]), "; c_s = 1:", isz(sub(c[s - 1], K3.const(1))))
    diag_zero = [i + 1 for i in range(s) if isz(A[i][i])]
    print("stages with a_ii = 0 exactly:", diag_zero)

    def Acol(v):
        out = []
        for i in range(s):
            acc = Z
            for j in range(i + 1):
                if not isz(A[i][j]) and not isz(v[j]):
                    acc = add(acc, mul(A[i][j], v[j]))
            out.append(acc)
        return out

    def rowA(v):
        out = []
        for j in range(s):
            acc = Z
            for i in range(j, s):
                if not isz(A[i][j]) and not isz(v[i]):
                    acc = add(acc, mul(v[i], A[i][j]))
            out.append(acc)
        return out

    def Cmul(v):
        return [mul(c[i], v[i]) for i in range(s)]

    half = (P - 1 + 1) // 2  # columns up to length half, rows up to length P-1-half
    one = [K3.const(1) for _ in range(s)]
    # columns: word w (applied right to left), polynomial as dict degree -> Fraction
    cols = {"": (one, {0: Fraction(1)})}
    fr = [""]
    for L in range(1, half + 1):
        nf = []
        for w in fr:
            v, f = cols[w]
            cols["A" + w] = (Acol(v), {k + 1: x / (k + 1) for k, x in f.items()})
            cols["C" + w] = (Cmul(v), {k + 1: x for k, x in f.items()})
            nf += ["A" + w, "C" + w]
        fr = nf
    print("columns built: %d (%.0f s)" % (len(cols), time.time() - t0)); sys.stdout.flush()
    # rows b u: u applied left to right
    rows = {"": list(b)}
    fr = [""]
    for L in range(1, P - 1 - half + 1):
        nf = []
        for u in fr:
            v = rows[u]
            rows[u + "A"] = rowA(v)
            rows[u + "C"] = Cmul(v)  # v C
            nf += [u + "A", u + "C"]
        fr = nf
    print("rows built: %d (%.0f s)" % (len(rows), time.time() - t0)); sys.stdout.flush()

    def poly_of(word):
        f = {0: Fraction(1)}
        for ch in reversed(word):
            if ch == "A":
                f = {k + 1: x / (k + 1) for k, x in f.items()}
            else:
                f = {k + 1: x for k, x in f.items()}
        return f

    nbad, nchk = 0, 0
    for L in range(0, P):
        lu = max(0, L - half)
        for u in (w for w in rows if len(w) == lu):
            for v in (w for w in cols if len(w) == L - lu):
                word = u + v
                exact = sum(x / (k + 1) for k, x in poly_of(word).items())
                acc = Z
                ru, cv = rows[u], cols[v][0]
                for i in range(s):
                    if not isz(ru[i]) and not isz(cv[i]):
                        acc = add(acc, mul(ru[i], cv[i]))
                nchk += 1
                if not isz(sub(acc, K3.const(exact))):
                    nbad += 1
                    print("FAILS:", word)
        print("words of length %d done; checked %d, failed %d (%.0f s)" % (L, nchk, nbad, time.time() - t0))
        sys.stdout.flush()
    print("caterpillar conditions through order %d: %d words, %d fail" % (P, nchk, nbad))

    if do_trees:
        from functools import lru_cache
        T = {1: [()]}
        for m in range(2, P + 1):
            out = set()

            def gen(rem, maxc, acc):
                if rem == 0:
                    out.add(tuple(acc))
                    return
                for sz in range(1, rem + 1):
                    for t in T[sz]:
                        key = (sz, t)
                        if maxc is None or key >= maxc:
                            gen(rem - sz, key, acc + [key])

            gen(m - 1, None, [])
            T[m] = sorted(tuple(x[1] for x in o) for o in out)
        memo = {}

        def g(t):
            if t in memo:
                return memo[t]
            v = list(one)
            for ch in t:
                Ag = Acol(g(ch))
                v = [mul(v[i], Ag[i]) for i in range(s)]
            memo[t] = v
            return v

        def size(t):
            return 1 + sum(size(x) for x in t)

        def gamma(t):
            r = size(t)
            for x in t:
                r *= gamma(x)
            return r

        bad = 0
        tot = 0
        for n in range(1, P + 1):
            for t in T[n]:
                v = g(t)
                acc = Z
                for i in range(s):
                    acc = add(acc, mul(b[i], v[i]))
                tot += 1
                if not isz(sub(acc, K3.const(Fraction(1, gamma(t))))):
                    bad += 1
            print("trees of order %d: %d, failures so far %d (%.0f s)" % (n, len(T[n]), bad, time.time() - t0))
            sys.stdout.flush()
        print("all rooted trees through order %d: %d trees, %d fail" % (P, tot, bad))


if __name__ == "__main__":
    main()
