"""C5: exact verification of an explicit RK tableau over K = Q(s, t) (certifier, 2026-12-04).

Reads an exact tableau file (recognize.py format), and in exact arithmetic in K (knf.py, python-flint):
  - checks that A is strictly lower triangular (explicit method; the file format only allows i > j);
  - computes Phi(t) for all rooted trees t of order <= 11 (tree list from rkorder.py: 3047 trees; count asserted)
    by the recursion Phi(t)_i = prod_children (A Phi(u))_i, and checks b^T Phi(t) = 1/gamma(t) EXACTLY;
  - for the trees of order 12 (4766), encloses b^T Phi(t) - 1/gamma(t) in Arb (from the exact values) and
    reports one tree whose enclosure excludes 0 (order exactly 11);
  - prints the real values (Arb enclosures) of c, b and max |a_ij| for the embedding s, t > 0.
Usage: python verify_exact.py EXACT_FILE
"""
import sys
import time
from fractions import Fraction

from flint import fmpq, arb, ctx

sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from knf import K  # noqa: E402
from rkorder import trees, gamma  # noqa: E402

S = 19


def kval(coords):
    a = [fmpq(c.numerator, c.denominator) for c in coords[:4]]
    b = [fmpq(c.numerator, c.denominator) for c in coords[4:]]
    from flint import fmpq_poly
    return K(fmpq_poly(a), fmpq_poly(b))


def read(path):
    A = [[None] * S for _ in range(S)]
    b = [None] * S
    for line in open(path):
        if not line.strip() or line.startswith("#"):
            continue
        f = line.split()
        if f[0] == "a":
            i, j = int(f[1]) - 1, int(f[2]) - 1
            assert 0 <= j < i < S, "not strictly lower triangular"
            A[i][j] = kval([Fraction(x) for x in f[3:11]])
        else:
            i = int(f[1]) - 1
            b[i] = kval([Fraction(x) for x in f[2:10]])
    return A, b


def main():
    t0 = time.time()
    A, b = read(sys.argv[1])
    rows = [[(j, A[i][j]) for j in range(i) if A[i][j] is not None] for i in range(S)]
    Z = K(0)
    Aphi = {}
    nz12 = None
    counts = {}
    for n in range(1, 13):
        ts = trees(n)
        counts[n] = len(ts)
        bad = 0
        for t in ts:
            v = [K(1)] * S
            for u in t:
                w = Aphi[u]
                v = [p * q for p, q in zip(v, w)]
            res = Z
            for i in range(S):
                if b[i] is not None:
                    res = res + b[i] * v[i]
            res = res - K(fmpq(1, gamma(t)))
            if n <= 11:
                if not res.is_zero():
                    bad += 1
                    if bad <= 3:
                        print(f"order {n}: condition NOT satisfied for tree {t}: {res.arb()}", flush=True)
                if n <= 10:
                    Aphi[t] = [sum((a * v[j] for j, a in rows[i]), Z) for i in range(S)]
            elif nz12 is None:
                ctx.dps = 30
                e = res.arb()
                if not e.contains(0):
                    nz12 = (t, e)
        if n <= 11:
            print(f"order {n}: {len(ts)} trees, conditions violated: {bad} ({time.time() - t0:.0f} s)", flush=True)
    assert sum(counts[n] for n in range(1, 12)) == 3047
    print("order 12:", "condition violated for tree", nz12[0], "value", nz12[1] if nz12 else "NONE FOUND")
    ctx.dps = 20
    c = [sum((a for _, a in rows[i]), Z) for i in range(S)]
    print("c =", [str(x.arb()) for x in c])
    print("b =", [str(x.arb()) if x is not None else "0" for x in b])
    hmax = max(a.height_bits() for r in rows for _, a in r)
    print("max |a_ij| =", max(abs(a.arb()) for r in rows for _, a in r), "; largest coordinate height", hmax, "bits")


if __name__ == "__main__":
    main()
