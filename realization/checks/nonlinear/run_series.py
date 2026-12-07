"""Power series in h modulo P: python3 run_series.py p [p ...]. Order of the method, dense order of every generation,
valuations of the stage errors. The verifier is first tested on RK4 and against the tree test."""
import sys, time
import numpy as np
import build as F, verify as V

# calibration: classical RK4 has order 4 in both tests; the tree test and the series test agree on built methods
A = F.zeros(4, 4); A[1, 0] = A[2, 1] = F.el(1, 2); A[3, 2] = 1
b = np.array([F.el(1, 6), F.el(1, 3), F.el(1, 3), F.el(1, 6)])
assert V.tree_order(A, b, 6) == 4 and V.series_order(A, b, 7) == 4
for proof in (True, False):
    for p in [int(x) for x in sys.argv[1:]]:
        t = time.time()
        log = []
        A, c, b, n, e = F.method(p, seed=100 + p, proof=proof, log=log)
        t1 = time.time() - t
        o = V.series_order(A, b, p + 2)
        assert o == p, o
        assert A.shape[0] == F.acount(p, proof)
        gens = []
        for q, m, added, tot, B in log:
            K = m - 1
            assert added == (F.Delta(q, K) + (q + 1) + (K - q) if proof else F.Delta(q, K) + q)
            d = V.series_dense_order(A[:tot, :tot], B[:, :tot], m + 2)
            assert d == m, (d, m)
            v = V.valuations(A[:tot, :tot], c[:tot], m + 2)
            assert min(v[tot - added:]) == q + 1
            gens.append((q, m, added))
        print("proof" if proof else "plain", "p", p, "stages", A.shape[0], "(n,e)", (n, e), "order", o,
              "generations (q, dense order, stages added)", gens, "build %.1fs total %.1fs" % (t1, time.time() - t), flush=True)
