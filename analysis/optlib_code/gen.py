"""Generate shared random starts (search.py's 'nodes' init) and export rkfast instruction tables."""
import sys, json
import numpy as np
sys.path.insert(0, "/Users/user/Research/Projects/2026_high_order_exact_RK/search")
from search import random_start
from rkfast import Evaluator
from rkorder import gamma
for (s, p, n, seed) in [(7, 6, 200, 101), (9, 7, 150, 102), (11, 8, 60, 103), (12, 9, 2, 104), (16, 10, 2, 105)]:
    rng = np.random.default_rng(seed)
    X = np.array([random_start(rng, s, "nodes") for _ in range(n)])
    np.savetxt(f"starts_s{s}_p{p}.txt", X, fmt="%.17e")
    ev = Evaluator(s, p)
    T = ev.table
    lev = [[v.tolist() for v in L] for L in T.levels]
    json.dump({"s": s, "p": p, "n": T.n, "levels": lev, "selected": T.selected.tolist(),
               "gamma": [gamma(t) for t in ev.trees], "order": [len(str(t)) and None for t in ev.trees]},
              open(f"table_s{s}_p{p}.json", "w"))
    # check: residual at first start
    np.savetxt(f"res0_s{s}_p{p}.txt", ev.residual(X[0]), fmt="%.17e")
    print(s, p, T.n, len(T.selected), ev.nvar)
