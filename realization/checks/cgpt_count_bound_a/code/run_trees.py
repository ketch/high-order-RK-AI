"""All rooted trees modulo P: python3 run_trees.py PMAX [NSEEDS]
For modes proof (as written), tri, trigen (refinement), trinofree (control): order exactly p (all trees of order
<= p hold, number of failing trees of order p+1), stage count = formula = layer simulation of counts.py, dense order
K+1 of every generation on all trees. Negative controls: one perturbed entry of A (row sum kept) and of b."""
import sys, time, random
import build as F, verify as V, counts as C
pmax = int(sys.argv[1]); nseeds = int(sys.argv[2]) if len(sys.argv) > 2 else 1
L = V.trees(pmax + 1)
# calibration: RK4
A = F.zeros(4, 4); A[1, 0] = A[2, 1] = F.el(1, 2); A[3, 2] = 1
import numpy as np
b = np.array([F.el(1, 6), F.el(1, 3), F.el(1, 3), F.el(1, 6)])
assert V.tree_order(A, b, 6, L) == 4
for mode in ('proof', 'tri', 'trigen', 'trinofree'):
    for p in range(3, pmax + 1):
        for seed in range(nseeds):
            t = time.time()
            log, st = [], {}
            A, c, b, n, e = F.method(p, seed=1000 * seed + p, mode=mode, log=log, stats=st)
            o, bad = V.tree_order(A, b, p + 1, L, True)
            assert o == p and bad.get(p + 1, 0) > 0, (mode, p, o)
            N = A.shape[0]
            assert N == F.acount(p, mode)
            if mode == 'proof':
                assert N == C.sim_a(p, 'written')
            if mode in ('tri', 'trigen'):
                assert N == C.sim_a(p, 'tri')
            gens = []
            for q, m, added, tot, B in log:
                d = V.tree_dense_order(A, B, m + 1, L)
                assert d == m, (d, m)
                gens.append((q, m, added))
            # negative controls: perturb A in one row (two entries, row sum kept) and b (two entries, sum kept)
            rng = random.Random(p)
            rows = [i for i in range(N) if sum(1 for x in A[i, :i] if x != 0) >= 2]
            i = rows[len(rows) // 2]
            j1, j2 = [j for j in range(i) if A[i, j] != 0][:2]
            A2 = A.copy(); d = rng.randrange(1, F.P)
            A2[i, j1] = F.red(A2[i, j1] + d); A2[i, j2] = F.red(A2[i, j2] - d)
            oA = V.tree_order(A2, b, p + 1, L)
            b2 = b.copy(); b2[0] = F.red(b2[0] + d); b2[N - 1] = F.red(b2[N - 1] - d)
            ob = V.tree_order(A, b2, p + 1, L)
            assert oA < p and ob < p
            print(mode, "p", p, "seed", seed, "stages", N, "(n,e)", (n, e), "generations (q, dense order, stages)", gens,
                  "order", o, "failing trees at p+1:", bad[p + 1], "of", V.NTREES[p + 1],
                  "| fronts: free", st.get('free', 0), "surplus", st.get('surplus', 0), "slopes checked", st.get('slopes', 0),
                  "layers without eps", st.get('no_eps_layers', 0),
                  "| perturbed A, b: order", oA, ob, "%.1fs" % (time.time() - t), flush=True)
print("done")
