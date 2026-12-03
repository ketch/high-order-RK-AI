"""For each order-11 design that structured2 could not build: find the first stage K at which the
stage-order constraints of stages 1..K have no solution (consistent_point on the truncated design,
small trees only, so it is cheap). Usage: python hi/prefix_diag.py [tries]"""
import sys, time
import numpy as np
sys.path.insert(0, ".")
import designs_hi as H
import structured2 as S2
from rkorder import trees

tries = int(sys.argv[1]) if len(sys.argv) > 1 else 8
built = {"lob17_p11_o12333_q4_seq3451122345_u012", "lob18_p11_o123334_q4445555555_seq3451122345_u012"}
for name, d in H.DESIGNS.items():
    if d["p"] != 11 or name in built:
        continue
    t0 = time.time()
    qmax = max(d["order"])
    small = [t for n in range(1, qmax + 1) for t in trees(n)]
    lo = None
    for K in range(4, len(d["node"]) + 1):
        dK = dict(d, node=d["node"][:K], order=d["order"][:K], cp_tries=tries)
        try:
            S2.consistent_point(dK, small, np.random.default_rng(1), tries=tries)
        except RuntimeError:
            lo = K
            break
    if lo is None:
        print(name, "all prefixes built", round(time.time() - t0, 1), "s", flush=True)
    else:
        print(name, "first failing stage", lo, "(order", d["order"][lo - 1], ") previous orders",
              d["order"][:lo - 1], round(time.time() - t0, 1), "s", flush=True)
