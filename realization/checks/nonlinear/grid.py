"""Theorem 1 for all q <= qmax, q+1 <= K <= 2q+1, and Theorem E (I = 0) for all n <= nmax, 0 <= e <= n (not only the pairs
used in Theorem 3); second seeds and dimensions for the series test. Modulo P. python3 grid.py qmax nmax"""
import random, sys
import build as F, verify as V
qmax, nmax = int(sys.argv[1]), int(sys.argv[2])
cnt = 0
for q in range(1, qmax + 1):
    for K in range(q + 1, 2 * q + 2):
        for proof in (True, False):
            rng = random.Random(1000 * q + K)
            N = F.Dcount(q, proof) + F.Delta(q, K) + ((q + 1) + (K - q) if proof else q)
            tab, B = F.dense(q, rng, proof, N)
            s0 = tab.n
            B = F.generation(tab, B, q, K, rng, proof)
            assert tab.n == N
            assert V.series_dense_order(tab.A, B, K + 3) == K + 1
            v = V.valuations(tab.A, tab.c, K + 3)
            assert min(v[s0:]) == q + 1          # every new stage is accurate to order q, some not better
            cnt += 1
print("Theorem 1:", cnt, "generations with q <=", qmax, "have exactly dense order K+1, the stated count, and stage errors of valuation q+1")
cnt = 0
for n in range(1, nmax + 1):
    for e in range(0, n + 1):
        rng = random.Random(100 * n + e)
        N = F.Dcount(n) + n + 1 + (F.Delta(0, e) if e else 0) + e
        tab, B = F.dense(n, rng, True, N)
        b = F.endpoint(tab, B, n, e, rng, True)
        assert V.series_order(tab.A, b, n + e + 4) == n + e + 2
        cnt += 1
print("Theorem E, I = 0:", cnt, "pairs (n,e) with e <= n <=", nmax, "give exactly order n+e+2")
for p in (20, 30):
    A, c, b, n, e = F.method(p, seed=7)
    for dim, seed in ((1, 1), (2, 2), (4, 3), (6, 4)):
        assert V.series_order(A, b, p + 2, dim, seed) == p
    print("p", p, ": order p also for systems of dimension 1, 2, 4, 6 with other random coefficients")
