"""All rooted trees: python3 run_trees.py pmax. Modulo P. Stage count, dense order of every generation, order p, failure at p+1."""
import sys, time
import build as F, verify as V
pmax = int(sys.argv[1])
L = V.trees(pmax + 1)
for proof in (True, False):
    for p in range(3, pmax + 1):
        t = time.time()
        log = []
        try:
            A, c, b, n, e = F.method(p, seed=p, proof=proof, log=log)
        except AssertionError as ex:
            assert not proof
            print("plain", p, "not built:", ex); continue
        o, bad = V.tree_order(A, b, p + 1, L, True)
        assert o == p and A.shape[0] == F.acount(p, proof)
        gens = []
        for q, m, added, tot, B in log:
            K = m - 1
            assert added == (F.Delta(q, K) + (q + 1) + (K - q) if proof else F.Delta(q, K) + q)
            d = V.tree_dense_order(A, B, m + 1, L)
            assert d == m, (d, m)
            gens.append((q, m, added))
        print("proof" if proof else "plain", "p", p, "stages", A.shape[0], "n,e", n, e, "generations (q, dense order, stages)", gens,
              "order", o, "failures at p+1:", bad[p + 1], "of", V.NTREES[p + 1], "%.1fs" % (time.time() - t), flush=True)
