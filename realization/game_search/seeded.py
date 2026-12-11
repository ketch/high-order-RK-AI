"""Beam search (search.py) started from prefixes of the pipeline (pipeline.py).

usage: python seeded.py k B seed s0,s1,... [special] [out.json]
For each prefix length s (number of pipeline stages kept), all prefixes are put in the initial beam together.
"""
import sys
import numpy as np
from search import beam, report
from pipeline import build, N1

k, B, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
pre = [int(x) for x in sys.argv[4].split(",")]
special = int(sys.argv[5]) if len(sys.argv) > 5 else 1
out = sys.argv[6] if len(sys.argv) > 6 else None
rng = np.random.default_rng(seed)
full = build(k, rng)
print(f"pipeline k={k}: {full.n} stages (N1 = {N1(k)}), done {full.done()}", flush=True)
init = [build(k, rng, stop=s) for s in pre]
best, el = beam(k, B, seed, 1.0, [1, 2, 3], -1, 2, special, 1, init=init, rng=rng)
report(best, k, el, sys.argv[1:], out)
