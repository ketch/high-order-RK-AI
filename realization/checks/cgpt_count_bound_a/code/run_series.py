"""Power series in h modulo P: python3 run_series.py MODE p [p ...]. Order exactly p of the method (y' = h f(y),
three-dimensional system with exponential, quadratic and cubic terms), dense order exactly K+1 of every generation,
smallest valuation of the new stage errors q+1, stage count = formula = layer simulation (counts.py)."""
import sys, time
import numpy as np
import build as F, verify as V, counts as C
mode = sys.argv[1]
A = F.zeros(4, 4); A[1, 0] = A[2, 1] = F.el(1, 2); A[3, 2] = 1
b = np.array([F.el(1, 6), F.el(1, 3), F.el(1, 3), F.el(1, 6)])
assert V.tree_order(A, b, 6) == 4 and V.series_order(A, b, 7) == 4
for p in [int(x) for x in sys.argv[2:]]:
    t = time.time()
    log, st = [], {}
    A, c, b, n, e = F.method(p, seed=100 + p, mode=mode, log=log, stats=st)
    t1 = time.time() - t
    o = V.series_order(A, b, p + 2)
    assert o == p, o
    N = A.shape[0]
    assert N == F.acount(p, mode)
    if mode in ('proof', 'tri', 'trigen'):
        assert N == C.sim_a(p, 'written' if mode == 'proof' else 'tri'), (N, F.acount(p, mode))
    gens = []
    for q, m, added, tot, B in log:
        d = V.series_dense_order(A[:tot, :tot], B[:, :tot], m + 2)
        assert d == m, (d, m)
        v = V.valuations(A[:tot, :tot], c[:tot], m + 2)
        assert min(v[tot - added:]) == q + 1
        gens.append((q, m, added))
    print(mode, "p", p, "stages", N, "(n,e)", (n, e), "order", o, "generations (q, dense order, stages added)", gens,
          "| free", st.get('free', 0), "surplus", st.get('surplus', 0), "slopes checked", st.get('slopes', 0),
          "build %.1fs total %.1fs" % (t1, time.time() - t), flush=True)
print("done")
