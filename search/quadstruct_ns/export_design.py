"""Export a quadstruct.py design, its random starts and reference values for the Julia driver.

Usage: python3 export_design.py DESIGN nstarts seed [--zscale=0.3] [--bound=inf] [--wD=1]
Writes, in data/:
  design_<DESIGN>.json       the parametrization (groups, rows with pivots, weights) and residual options;
  starts_<DESIGN>_seed<seed>.txt   nstarts rows: the starts qs_search.py draws with this seed (same rng
                                   sequence: quadstruct.random_start(d, rng, zscale) per start);
  ref_<DESIGN>_seed<seed>_{r,J}.txt  residual and Jacobian of quadstruct.make_fast at the first 3 starts
                                   (stacked), for the Julia port's self-check;
  table_s<s>_p<p>.json       rkfast's instruction table (as reduced_ns/gen_starts.py writes it).
Only designs with rows="pivot" and bfree=True are supported by the Julia port; others raise.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import quadstruct as Q  # noqa: E402
from rkfast import Evaluator  # noqa: E402
from rkorder import gamma  # noqa: E402


def design_dict(d):
    if d.rows != "pivot" or not d.bfree:
        raise ValueError(f"{d.name}: the Julia port supports rows='pivot' with bfree=True only")
    groups = []
    for k, (g, v) in enumerate(d.groups):
        groups.append({"stages": list(g), "value": v, "param": d.node_param.get(k)})
    rows = []
    for i in range(2, d.s + 1):
        cols = d.allowed[i]
        piv = d.pivots[i]
        free = [j for j in cols if j not in piv]
        z = d.z_off.get(i)
        assert (z is None) == (len(free) == 0)
        rows.append({"i": i, "q": d.q.get(i, 1), "pivots": piv, "free": free,
                     "zoff": z[0] if z else None})
    return {"name": d.name, "s": d.s, "p": d.p, "nparams": d.nparams,
            "node_group": [d.node_group[i] for i in range(1, d.s + 1)],
            "groups": groups, "rows": rows,
            "bstages": d.bstages, "boff": d.b_off[0]}


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=") for a in sys.argv[1:] if a.startswith("--"))
    name, n, seed = args[0], int(args[1]), int(args[2])
    zscale = float(opts.get("zscale", 0.3))
    bound = float(opts.get("bound", "inf"))
    wD = float(opts.get("wD", 1.0))
    d = Q.DESIGNS[name]
    data = os.path.join(HERE, "data")
    os.makedirs(data, exist_ok=True)
    dd = design_dict(d)
    dd.update({"wD": wD, "bound": bound if np.isfinite(bound) else None})
    json.dump(dd, open(os.path.join(data, f"design_{name}.json"), "w"), indent=1)
    rng = np.random.default_rng(seed)
    Z = np.array([Q.random_start(d, rng, zscale=zscale) for _ in range(n)])
    np.savetxt(os.path.join(data, f"starts_{name}_seed{seed}.txt"), Z, fmt="%.17e")
    F, J, _, _ = Q.make_fast(d, wD=wD, bound=bound)
    R = np.concatenate([F(Z[k]) for k in range(3)])
    JJ = np.vstack([J(Z[k]) for k in range(3)])
    np.savetxt(os.path.join(data, f"ref_{name}_seed{seed}_r.txt"), R, fmt="%.17e")
    np.savetxt(os.path.join(data, f"ref_{name}_seed{seed}_J.txt"), JJ, fmt="%.17e")
    ev = Evaluator(d.s, d.p)
    T = ev.table
    json.dump({"s": d.s, "p": d.p, "n": T.n, "levels": [[v.tolist() for v in L] for L in T.levels],
               "selected": T.selected.tolist(), "gamma": [gamma(t) for t in ev.trees]},
              open(os.path.join(data, f"table_s{d.s}_p{d.p}.json"), "w"))
    print(name, "params", d.nparams, "starts", Z.shape, "residuals", len(F(Z[0])))


if __name__ == "__main__":
    main()
