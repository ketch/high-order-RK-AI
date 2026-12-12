"""Manager's independent exact check of analysis/certify18/s18_p11_exact_lob18_k156A.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) (written separately
from verify18.py; shares only the input file and python-flint's exact fmpq_poly arithmetic).
Checks: m(x) changes sign on the stated rational interval (a real root exists there); A strictly lower
triangular; b^T Phi(t) = 1/gamma(t) exactly in Q[x]/(m) for all rooted trees of order <= 11 (count 3047)."""
import sys
from functools import lru_cache
from fractions import Fraction as F
import flint
P = flint.fmpq_poly
path = sys.argv[1]
A, b, m, root = {}, {}, None, None
for line in open(path):
    if not line.strip() or line.startswith('#'): continue
    w = line.split()
    if w[0] == 'field': m = P([flint.fmpq(F(z).numerator, F(z).denominator) for z in w[1:]])
    elif w[0] == 'root': root = (F(w[1]), F(w[2]))
    elif w[0] == 'a': A[(int(w[1]), int(w[2]))] = P([flint.fmpq(F(z).numerator, F(z).denominator) for z in w[3:]])
    elif w[0] == 'b': b[int(w[1])] = P([flint.fmpq(F(z).numerator, F(z).denominator) for z in w[2:]])
assert m is not None and root is not None
s = max(max(i for i, j in A), max(b))
assert all(j < i for i, j in A), "not explicit"
def ev(poly, r):
    v = F(0)
    for k, c in enumerate(poly.coeffs()):
        v += F(int(c.p), int(c.q)) * r ** k
    return v
lo, hi = root
assert lo < hi and ev(m, lo) * ev(m, hi) < 0, "no sign change of m on the interval"
red = lambda p: p % m
@lru_cache(None)
def trees(n):
    if n == 1: return ((),)
    out = set()
    def parts(rem, mx, mt):
        if rem == 0: yield (); return
        for sz in range(min(rem, mx), 0, -1):
            for t in trees(sz):
                if sz == mx and mt is not None and t > mt: continue
                for rest in parts(rem - sz, sz, t): yield (t,) + rest
    for p in parts(n - 1, n - 1, None): out.add(tuple(sorted(p)))
    return tuple(sorted(out))
def order(t): return 1 + sum(order(c) for c in t)
@lru_cache(None)
def gamma(t):
    g = order(t)
    for c in t: g *= gamma(c)
    return g
zero, one = P([0]), P([1])
@lru_cache(None)
def Phi(t):                      # vector over stages 1..s
    v = [one] * s
    for ch in t:
        w = APhi(ch)
        v = [red(v[i] * w[i]) for i in range(s)]
    return tuple(v)
@lru_cache(None)
def APhi(t):
    w = Phi(t)
    return tuple(red(sum((A.get((i + 1, j + 1), zero) * w[j] for j in range(i)), zero)) for i in range(s))
counts, bad = [], 0
for n in range(1, 12):
    T = trees(n); counts.append(len(T))
    for t in T:
        val = red(sum((b.get(i + 1, zero) * Phi(t)[i] for i in range(s)), zero))
        if val != P([flint.fmpq(1, gamma(t))]): bad += 1
print("stages", s, "trees per order", counts, "total", sum(counts), "violations", bad)
assert sum(counts) == 3047 and bad == 0
print("ALL 3047 ORDER CONDITIONS OF ORDER <= 11 HOLD EXACTLY (manager's independent check)")
