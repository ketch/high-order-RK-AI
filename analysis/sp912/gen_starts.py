"""Write the random starts used by search_sp.py (start k <-> rng seed seed+k) to a raw float64 file
(row k = reduced x of start k), so the Julia driver uses identical starts.
usage: python gen_starts.py p s k0 k1 out.bin [seed=1000] [fixcs=0] [c2=rand|lrand|<float>] [sigma=<float>]  (lrand: log-uniform in [0.02, 1.5]; sigma: add N(0,sigma^2) noise to A and b)
(c2 as in search_sp.py: same draws, so the starts are identical)"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from spinejit import Spine, random_start
p, s, k0, k1 = map(int, sys.argv[1:5]); out = sys.argv[5]
opt = dict(a.split("=") for a in sys.argv[6:])
seed = int(opt.get("seed", 1000)); fixcs = int(opt.get("fixcs", 0))
sp = Spine(s, p)
X = []
for k in range(k0, k1):
    rng = np.random.default_rng(seed + k)
    A, b = random_start(s, rng)
    if fixcs:
        A[-1] *= 1.0 / A[-1].sum()
    if "c2" in opt:
        A[1, 0] = (np.random.default_rng(10**6 + seed + k).uniform(0.03, 0.3) if opt["c2"] == "rand" else np.exp(np.random.default_rng(10**6 + seed + k).uniform(np.log(0.02), np.log(1.5)))) if opt["c2"] in ("rand", "lrand") else float(opt["c2"])
    if "sigma" in opt:  # wider starts: add N(0, sigma^2) noise to strict-lower A and to b
        g = np.random.default_rng(2 * 10**6 + seed + k); sg = float(opt["sigma"])
        A = A + sg * np.tril(g.standard_normal((s, s)), -1); b = b + sg * g.standard_normal(s)
        if fixcs:
            A[-1] *= 1.0 / A[-1].sum()
    X.append(sp.from_full(A, b))
np.asarray(X, dtype="<f8").tofile(out)
print(len(X), "starts of length", sp.nx, "->", out)
