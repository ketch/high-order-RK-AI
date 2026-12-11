"""Usage: python3 wb_run.py <p> <kind> <nsamples> [seed]: window bound W for random beta of the given kind."""
import sys, random
import catlib as L
from catlib import Mod
from profiles import sampler
from tri_bound import window_bound
p = int(sys.argv[1]); kind = sys.argv[2]; ns = int(sys.argv[3]); seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
draw, dim = sampler(p, kind, random.Random(seed))
for _ in range(ns):
    g = L.conjugate(draw(), p, one=Mod(1), zero=Mod(0))
    W, arg = window_bound(g, p, L.rank_mod)
    print('p=%d kind=%s (dim %d): W = %d at (a, a\', j, k, j1, k1) = %s' % (p, kind, dim, W, arg))
