"""Random starts of search/reduced_search.py (same rng sequence: start(rng, s) with default_rng(seed)) and
reference residuals for checking the Julia port. Usage: python3 gen_reduced_starts.py s p nstarts seed"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.environ.get("RK_SEARCH", os.path.join(HERE, "../../../search")))
from reduced_search import start
from reduced import make_reduced_residual
s, p, n, seed = map(int, sys.argv[1:5])
rng = np.random.default_rng(seed)
Z = np.array([start(rng, s) for _ in range(n)])
np.savetxt(os.path.join(HERE, f"data/rstarts_s{s}_p{p}.txt"), Z, fmt="%.17e")
F, J, X, nord = make_reduced_residual(s, p)
np.savetxt(os.path.join(HERE, f"data/rres0_s{s}_p{p}.txt"), np.asarray(F(Z[0])), fmt="%.17e")
np.savetxt(os.path.join(HERE, f"data/rjac0_s{s}_p{p}.txt"), np.asarray(J(Z[0])), fmt="%.17e")
print(Z.shape, nord)
