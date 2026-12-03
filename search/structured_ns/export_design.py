"""Export a structured2.py design to JSON for the Julia port, with reference values and shared starts.

Usage: python3 export_design.py DESIGN nstarts [nref] [--nojax] [--module=designs_hi]
--nojax: reference values from the Python fast path only (res/jac; no JAX compile, for orders >= 11).
--module: Python module holding the DESIGNS dict (default designs).
Writes, in data/:
  design_{DESIGN}.json       everything the Julia build needs: nodes, free nodes, stage orders, the
                             small trees (children as indices, order, gamma), the pivot plan of every
                             row (sel, piv; 0-based, as computed by structured2.System), node groups
                             (stages, quadrature weight), parameter offsets, nparams.
  table_s{s}_p{p}.json       rkfast instruction table (same format as ../reduced_ns/gen_starts.py).
  starts_{DESIGN}.txt        nstarts rows: start k = System.random_start(default_rng([1, k])), the
                             starts of ../calib_lm.py.
  ref_{DESIGN}.json          nref random z (default_rng(777)) with residual and Jacobian from the
                             all-JAX path (res_jax / jac_jax) and from the Python fast path (res / jac).
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import designs  # noqa: E402
import structured2 as S2  # noqa: E402
from rkfast import Evaluator  # noqa: E402
from rkorder import gamma, order  # noqa: E402


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    flags = [a for a in sys.argv[1:] if a.startswith("--")]
    nojax = "--nojax" in flags
    mod = designs
    for fl in flags:
        if fl.startswith("--module="):
            import importlib
            mod = importlib.import_module(fl.split("=", 1)[1])
    name, nstarts = args[0], int(args[1])
    nref = int(args[2]) if len(args) > 2 else 5
    d = mod.DESIGNS[name]
    S = S2.System(d, d["p"])
    s, p = S.s, S.p
    os.makedirs(os.path.join(HERE, "data"), exist_ok=True)
    idx = {t: k for k, t in enumerate(S.small)}
    small = [{"children": [idx[u] for u in t], "order": order(t), "gamma": gamma(t)} for t in S.small]
    plan = {str(i): {"sel": list(map(int, S.plan[i][0])), "piv": list(map(int, S.plan[i][1]))}
            for i in range(1, s)}
    offsets = {f"{k[0]}{k[1]}": list(v) for k, v in S.offsets.items()}
    out = {
        "name": name, "s": s, "p": p, "nparams": S.nparams,
        "node": [None if v is None else float(v) for v in d["node"]],
        "free_nodes": S.free_nodes, "order": d["order"], "D1": d.get("D1", True),
        "small": small, "plan": plan,
        "groups": [{"node": float(v), "stages": list(map(int, st)), "w": float(w)} for v, st, w in S.groups],
        "offsets": offsets,
    }
    json.dump(out, open(os.path.join(HERE, "data", f"design_{name}.json"), "w"), indent=1)
    ev = Evaluator(s, p)
    T = ev.table
    json.dump({"s": s, "p": p, "n": T.n, "levels": [[v.tolist() for v in L] for L in T.levels],
               "selected": T.selected.tolist(), "gamma": [gamma(t) for t in ev.trees]},
              open(os.path.join(HERE, "data", f"table_s{s}_p{p}.json"), "w"))
    assert [gamma(t) for t in ev.trees] == [gamma(t) for t in S.ts], "tree order differs from structured2"
    Z = np.array([S.random_start(np.random.default_rng([1, k])) for k in range(nstarts)])
    np.savetxt(os.path.join(HERE, "data", f"starts_{name}.txt"), Z, fmt="%.17e")
    rng = np.random.default_rng(777)
    refs = []
    for _ in range(nref):
        z = S.random_start(rng)
        ref = {"z": z.tolist(), "r_fast": S.res(z).tolist(), "J_fast": S.jac(z).tolist()}
        if not nojax:
            ref["r_jax"] = np.asarray(S.res_jax(z)).tolist()
            ref["J_jax"] = np.asarray(S.jac_jax(z)).tolist()
        refs.append(ref)
    json.dump(refs, open(os.path.join(HERE, "data", f"ref_{name}.json"), "w"))
    print(name, "s", s, "p", p, "nparams", S.nparams, "residuals", len(refs[0]["r_fast"]),
          "small trees", len(small), "table n", T.n)


if __name__ == "__main__":
    main()
