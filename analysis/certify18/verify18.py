"""Exact verification of an 18-stage explicit RK tableau over a number field (certifier18, 2026-12-04).

Input file (lines; '#' comments):
  field m_0 m_1 ... m_d          rational coefficients of a polynomial m (constant first), d = deg m
  root LO HI                     rational endpoints of an interval [LO, HI] isolating a real root alpha of m
  a i j q_0 ... q_{d-1}          a_ij = sum_k q_k alpha^k  (1 <= j < i <= 18; entries not listed are 0)
  b i q_0 ... q_{d-1}            b_i likewise
Every entry is an element of the ring R = Q[x]/(m); evaluation at alpha is a ring homomorphism R -> real
numbers (m(alpha) = 0), so an identity checked exactly in R holds for the real tableau obtained by x = alpha.
(Irreducibility of m is not needed and not used; no division in R is performed.)
Checks:
  1. m(LO) and m(HI) have opposite signs (exact rational arithmetic), so a real root alpha lies in [LO, HI];
     if m' has no zero on [LO, HI] (Arb enclosure), the root there is unique.
  2. A is strictly lower triangular (explicit method): enforced by the format (j < i asserted).
  3. For every rooted tree t of order <= 11 (3047 trees, generated here independently of the search code),
     Phi(t)_i = prod over the children u of t of (A Phi(u))_i, and b^T Phi(t) = 1/gamma(t) EXACTLY in R.
  4. Real values: Arb enclosures of c = A 1, b and max |a_ij| at alpha (alpha enclosed by bisection in [LO, HI]).
Usage: python verify18.py TABLEAU
"""
import sys
import time
from fractions import Fraction
from functools import lru_cache

from flint import fmpq, fmpq_poly, arb, ctx

S = 18


@lru_cache(maxsize=None)
def trees(n):
    """rooted trees with n vertices as sorted tuples of children (canonical form)."""
    if n == 1:
        return ((),)
    out = set()

    def gen(rem, maxn, acc):
        if rem == 0:
            out.add(tuple(sorted(acc)))
            return
        for m in range(min(rem, maxn), 0, -1):
            for u in trees(m):
                gen(rem - m, m, acc + [u])
    gen(n - 1, n - 1, [])
    return tuple(sorted(out))


@lru_cache(maxsize=None)
def nverts(t):
    return 1 + sum(nverts(u) for u in t)


@lru_cache(maxsize=None)
def gamma(t):
    g = nverts(t)
    for u in t:
        g *= gamma(u)
    return g


def q(s):
    f = Fraction(s)
    return fmpq(f.numerator, f.denominator)


def read(path):
    m, lo, hi = None, None, None
    A = {}
    b = {}
    for line in open(path):
        if not line.strip() or line.startswith("#"):
            continue
        f = line.split()
        if f[0] == "field":
            m = fmpq_poly([q(v) for v in f[1:]])
        elif f[0] == "root":
            lo, hi = Fraction(f[1]), Fraction(f[2])
        elif f[0] == "a":
            i, j = int(f[1]), int(f[2])
            assert 1 <= j < i <= S, "entry not strictly lower triangular"
            A[(i - 1, j - 1)] = fmpq_poly([q(v) for v in f[3:]])
        elif f[0] == "b":
            b[int(f[1]) - 1] = fmpq_poly([q(v) for v in f[2:]])
    return m, lo, hi, A, b


def peval_q(p, x):
    r = Fraction(0)
    for k in range(p.degree(), -1, -1):
        c = p[k]
        r = r * x + Fraction(int(c.p), int(c.q))
    return r


def peval_arb(p, x):
    r = arb(0)
    for k in range(p.degree(), -1, -1):
        c = p[k]
        r = r * x + arb(int(c.p)) / arb(int(c.q))
    return r


def main():
    t0 = time.time()
    m, lo, hi, A, b = read(sys.argv[1])
    d = m.degree()
    for p in list(A.values()) + list(b.values()):
        assert p.degree() < d
    vlo, vhi = peval_q(m, lo), peval_q(m, hi)
    assert vlo * vhi < 0, "no sign change of m on [LO, HI]"
    print(f"field: degree {d}; m changes sign on [{float(lo)}, {float(hi)}] (exact): a real root alpha exists there")
    rows = [[(j, A[(i, j)]) for j in range(i) if (i, j) in A] for i in range(S)]
    one = fmpq_poly([1])
    zero = fmpq_poly([])
    APhi = {}
    nbad = 0
    total = 0
    for n in range(1, 12):
        ts = trees(n)
        for t in ts:
            v = [one] * S
            for u in t:
                w = APhi[u]
                v = [(x * y) % m for x, y in zip(v, w)]
            res = zero
            for i, bi in b.items():
                res = res + bi * v[i]
            res = (res % m) - fmpq(1, gamma(t))
            if not (res % m).is_zero():
                nbad += 1
                if nbad <= 3:
                    print("condition NOT satisfied for tree", t)
            if n <= 10:
                APhi[t] = [sum((a * v[j] for j, a in rows[i]), zero) % m for i in range(S)]
        total += len(ts)
        print(f"order {n}: {len(ts)} trees checked exactly, violations so far {nbad} ({time.time() - t0:.0f} s)",
              flush=True)
    assert total == 3047, total
    print("RESULT:", "all 3047 order conditions of order <= 11 hold exactly" if nbad == 0 else f"{nbad} violations")
    # real values: exact rational bisection of [LO, HI] (sign changes), then an Arb ball for alpha
    L, H = lo, hi
    sL = peval_q(m, L) > 0
    for _ in range(170):
        M = (L + H) / 2
        vM = peval_q(m, M)
        if vM == 0:
            L = H = M
            break
        if (vM > 0) == sL:
            L = M
        else:
            H = M
    ctx.dps = 50
    al = arb((arb(L.numerator) / L.denominator + arb(H.numerator) / H.denominator) / 2,
             arb(H.numerator) / H.denominator - arb(L.numerator) / L.denominator)
    iv = arb((arb(lo.numerator) / lo.denominator + arb(hi.numerator) / hi.denominator) / 2,
             (arb(hi.numerator) / hi.denominator - arb(lo.numerator) / lo.denominator) / 2)
    dm = peval_arb(m.derivative(), iv)
    print("m' on [LO, HI] encloses", dm, "-> root unique in the interval" if not dm.contains(0) else
          "-> uniqueness not shown (not needed for existence)")
    print("alpha in", al)
    ctx.dps = 20
    c = [sum((peval_arb(a, al) for _, a in rows[i]), arb(0)) for i in range(S)]
    print("c =", [str(x) for x in c])
    print("b =", [str(peval_arb(b[i], al)) if i in b else "0" for i in range(S)])
    print("max |a_ij| <=", max(abs(peval_arb(a, al)) for r in rows for _, a in r).upper())


if __name__ == "__main__":
    main()
