"""Local dimension (nx - numerical rank of J) of Sp(p,s) at solutions found by quick random LM searches.
usage: python dims.py p s nstarts"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
for d in ("../../search", "search"):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), d))
import numpy as np
from spinejit import Spine, random_start
from lm import lm
p, s, n = map(int, sys.argv[1:4])
sp = Spine(s, p); out = []
for k in range(n):
    A, b = random_start(s, np.random.default_rng(5000 + k)); x = sp.from_full(A, b)
    try:
        x = lm(sp.res, lambda z: sp(z)[1].copy(), x, "chol", 3000)[0]
    except np.linalg.LinAlgError:
        continue
    r, J = sp(x)
    if np.abs(r).max() > 1e-12: continue
    Af, bf, cf = sp.to_full(x)
    if max(np.abs(Af).max(), np.abs(bf).max()) > 100: continue
    sv = np.linalg.svd(J, compute_uv=False); g = sv[:-1] / sv[1:]; i = np.argmax(g)
    out.append((sp.nx - i - 1, g[i], cf[-1], cf[1]))
print(f"Sp({p},{s}) nx={sp.nx} eqs={sp.nw}: {len(out)}/{n} solutions; dims {sorted(set(o[0] for o in out))}; min gap {min([o[1] for o in out], default=0):.0e}; c_s range {min([o[2] for o in out], default=0):.12f}..{max([o[2] for o in out], default=0):.12f}")
