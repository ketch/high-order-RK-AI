"""Counts from the formulas and the proved closed bounds. Exact integers for the counts; floats only for closed forms."""
import math
import sys
sys.setrecursionlimit(10000)
NMAX = 60000
r = [0] * (NMAX + 1); S = [0] * (NMAX + 1)
m = 0
for i in range(1, NMAX + 1):
    if m * (m + 1) // 2 < i: m += 1
    r[i] = m; S[i] = S[i - 1] + m
    assert m <= math.sqrt(2 * i) + 0.5
T = lambda k: k * (k + 1) // 2
Delta = lambda q, K: S[K] - S[q] + T(r[K] - 1)
def D(n, extra=True):
    if n <= 2: return n
    K, q = n - 1, (n + 1) // 2 - 1
    assert q >= 1 and q + 1 <= K <= 2 * q + 1
    return D(q, extra) + Delta(q, K) + ((q + 1) + (K - q) if extra else q)
N1 = lambda e: 1 + (Delta(0, e) if e else 0)
def a(p, extra=True):
    n = (p - 1) // 2; e = p - n - 2
    assert 0 <= e <= n
    return D(n, extra) + n + N1(e) + (e if extra else 0)
c = 2 * math.sqrt(2) / 3
for n in range(1, 50001):
    assert D(n) <= c * n ** 1.5 + 4.5 * n + 2 <= c * n ** 1.5 + 5 * n + 2
for p in range(3, 100001):
    assert a(p) <= (2 / 3) * p ** 1.5 + 4 * p
def lower(p):
    q = p // 2
    return math.ceil((2 / 3) * (q - 3) ** 1.5 - q / 2)
if __name__ == "__main__":
    print("a(p) <= (2/3)p^1.5 + 4p and D(n) <= (2 sqrt2/3)n^1.5 + 4.5n + 2 asserted for 3 <= p <= 100000, n <= 50000")
    assert all(a(u) < (u * u - 2 * u + 8) // 4 for u in range(20, 100001, 2)) and a(18) >= (18 * 18 - 36 + 8) // 4
    print("first p with a(p) count below (p^2-2p+8)/4: with extra stages",
          next(p for p in range(4, 10000, 2) if all(a(u) < (u*u-2*u+8)//4 for u in range(p, p + 400, 2))),
          "plain", next(p for p in range(4, 10000, 2) if all(a(u, False) < (u*u-2*u+8)//4 for u in range(p, p + 400, 2))))
    print("%7s %12s %12s %10s %10s %12s %14s %14s %12s" % ("p", "lower", "count proof", "/p^1.5", "plain", "(2/3)p^1.5", "(2/3)p^1.5+4p", "(4/3)p^1.5", "proof/lower"))
    for p in (12, 20, 30, 40, 60, 100, 1000, 10000, 100000):
        print("%7d %12d %12d %10.4f %10d %12.0f %14.0f %14.0f %12.2f" % (p, lower(p), a(p), a(p) / p ** 1.5, a(p, False), 2/3*p**1.5, 2/3*p**1.5 + 4*p, 4/3*p**1.5, a(p)/max(lower(p),1)))
