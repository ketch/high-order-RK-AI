"""Random starts (search.py random_start, mode 'nodes': sorted uniform nodes in (0,1), so c_s < 1 at
the start; no c_s or D(1) condition is imposed) and rkfast tables for ns_driver.jl.
Usage: python gen_free_starts.py s p nstarts seed datadir"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "../../search"))
from search import random_start
from rkfast import Evaluator
from rkorder import gamma
s, p, n, seed = map(int, sys.argv[1:5]); D = sys.argv[5]
os.makedirs(D, exist_ok=True)
rng = np.random.default_rng(seed)
X = np.array([random_start(rng, s, "nodes") for _ in range(n)])
np.savetxt(os.path.join(D, f"starts_s{s}_p{p}.txt"), X, fmt="%.17e")
ev = Evaluator(s, p); T = ev.table
json.dump({"s": s, "p": p, "n": T.n, "levels": [[v.tolist() for v in L] for L in T.levels],
           "selected": T.selected.tolist(), "gamma": [gamma(t) for t in ev.trees]},
          open(os.path.join(D, f"table_s{s}_p{p}.json"), "w"))
print(s, p, n, seed, "trees:", len(ev.trees))
