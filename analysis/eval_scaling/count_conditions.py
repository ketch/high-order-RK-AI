"""How many order conditions does a Stepanov-type design satisfy by construction?

For a design from search/designs_hi.py (parametrization search/structured2.System: stage orders
imposed by solving each row for pivot entries, weights from the quadrature rule), evaluate the
weighted order residuals r_t = gamma(t) b.Phi(t) - 1 of x(z) at several random parameter points z.
A tree whose residual is at rounding level at every point is satisfied identically by the design
(independent of z), so a search need not evaluate it. D(1) is a residual in structured2, not built in,
so conditions that follow from D(1) are counted as remaining.

Also reported: the rank of the Jacobian (with respect to z) of the remaining order rows at a random
point, i.e. the number of locally independent constraints, and the number of parameters.

Usage: python3 count_conditions.py DESIGN [DESIGN ...]     (names as in designs_hi.DESIGNS)
"""
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "search"))
import numpy as np  # noqa: E402

from designs_hi import DESIGNS  # noqa: E402
import designs as _designs  # noqa: E402
from structured2 import System  # noqa: E402
from rkorder import all_trees, order  # noqa: E402

NPTS = 4


def main():
    for name in sys.argv[1:]:
        t0 = time.time()
        d = DESIGNS[name] if name in DESIGNS else _designs.DESIGNS[name]
        p = d["p"] if "p" in d else int(name.split("_p")[1].split("_")[0])
        S = System(d, p)
        ts = all_trees(p)
        rng = np.random.default_rng(2026)
        R = []
        for _ in range(NPTS):
            z = S.random_start(rng)
            v = np.asarray(S._small(z))
            x = np.ascontiguousarray(v[:S.nfull])
            R.append(S._r_order(x).copy())
        R = np.array(R)                                   # NPTS x ntrees
        scale = np.maximum(1.0, np.abs(R).max(axis=0))
        auto = np.all(np.abs(R) < 1e-10 * scale, axis=0)
        nonauto_min = np.min(np.max(np.abs(R[:, ~auto]), axis=0)) if (~auto).any() else np.nan
        auto_max = np.max(np.abs(R[:, auto])) if auto.any() else np.nan
        # Jacobian rank (z-space) of the remaining order rows at one random point
        z = S.random_start(rng)
        Jz = S.jac(z)[:len(ts)][~auto]
        sv = np.linalg.svd(Jz, compute_uv=False)
        rank = int(np.sum(sv > 1e-9 * sv[0]))
        gap = (sv[rank] / sv[rank - 1]) if rank < len(sv) else 0.0
        by_order = {}
        for t, a in zip(ts, auto):
            k = order(t)
            tot, na = by_order.get(k, (0, 0))
            by_order[k] = (tot + 1, na + (0 if a else 1))
        print(f"{name}: s={S.s} p={p} trees={len(ts)} params={S.nparams} "
              f"identically satisfied={int(auto.sum())} remaining={int((~auto).sum())} "
              f"(max |r| of satisfied {auto_max:.1e}, min over remaining of max|r| {nonauto_min:.1e}); "
              f"rank of remaining rows in z = {rank} (next/last sv {gap:.1e}); "
              f"remaining by order {[by_order[k][1] for k in sorted(by_order)]} "
              f"of {[by_order[k][0] for k in sorted(by_order)]}; {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
