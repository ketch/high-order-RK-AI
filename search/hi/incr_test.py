"""Run structured2.incremental_point on the order-11 designs the first two builders could not build
(stage-order constraints only; cheap). Usage: python hi/incr_test.py [name-substring]"""
import sys, time
import numpy as np
sys.path.insert(0, ".")
import designs_hi as H
import structured2 as S2
from rkorder import trees, order, gamma
built = {"lob17_p11_o12333_q4_seq3451122345_u012", "lob18_p11_o123334_q4445555555_seq3451122345_u012"}
sub = sys.argv[1] if len(sys.argv) > 1 else ""
for name, d in H.DESIGNS.items():
    if d["p"] != 11 or name in built or sub not in name:
        continue
    t0 = time.time()
    small = [t for n in range(1, max(d["order"]) + 1) for t in trees(n)]
    try:
        A = S2.incremental_point(d, small, np.random.default_rng(12345))
        f, _ = S2._cp_functions(d, small)
        print(name, "built: max|constraint|", float(np.max(np.abs(f(A[np.tril_indices(len(A), -1)])))),
              "max|A|", round(float(np.abs(A).max()), 3), "c", np.round(A.sum(1), 3).tolist(),
              round(time.time() - t0, 1), "s", flush=True)
    except RuntimeError as e:
        print(name, "FAILED:", e, round(time.time() - t0, 1), "s", flush=True)
