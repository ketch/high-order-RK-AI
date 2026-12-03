"""Shared random starts (search.py random_start, init='nodes') and rkfast instruction tables (JSON) for the
Julia drivers. Usage: python3 gen_starts.py s p nstarts seed   -> data/starts_s{s}_p{p}.txt, data/table_s{s}_p{p}.json
Same seed and nstarts prefix give the same starts (sequential rng), so the first 60 starts at (11,8) with
seed 103 are the ones used in the first comparison."""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "../../../search"))
from search import random_start
from rkfast import Evaluator
from rkorder import gamma
s, p, n, seed = map(int, sys.argv[1:5])
rng = np.random.default_rng(seed)
X = np.array([random_start(rng, s, "nodes") for _ in range(n)])
np.savetxt(os.path.join(HERE, f"data/starts_s{s}_p{p}.txt"), X, fmt="%.17e")
ev = Evaluator(s, p); T = ev.table
json.dump({"s": s, "p": p, "n": T.n, "levels": [[v.tolist() for v in L] for L in T.levels],
           "selected": T.selected.tolist(), "gamma": [gamma(t) for t in ev.trees]},
          open(os.path.join(HERE, f"data/table_s{s}_p{p}.json"), "w"))
print(s, p, n, seed, "tables:", T.n)
