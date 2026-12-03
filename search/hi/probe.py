"""For each order-11/12 design: build structured2.System (consistent point and pivot plan) and report
the parameter count, residual count, free entries per row and setup time.
Usage: python3 probe.py [design names]   (default: all designs in designs_hi)"""
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import faulthandler  # noqa: E402
import numpy as np  # noqa: E402
faulthandler.dump_traceback_later(300, repeat=True)   # where is the time going: stack every 5 min
import designs_hi  # noqa: E402
import structured2 as S2  # noqa: E402

names = sys.argv[1:] or list(designs_hi.DESIGNS)
for n in names:
    d = designs_hi.DESIGNS[n]
    t = time.time()
    try:
        S = S2.System(d, d["p"])
    except RuntimeError as e:          # reported, not hidden: the design has no consistent point found
        print(f"{n}: NO CONSISTENT POINT ({e})", flush=True)
        continue
    z = S.random_start(np.random.default_rng(1))
    r = S.res(z)
    free = [S.offsets[("z", i)][1] - S.offsets[("z", i)][0] for i in range(1, S.s)]
    print(f"{n}: s={S.s} params={S.nparams} residuals={len(r)} (order {len(S.ts)}) "
          f"free entries per row {free} setup {time.time() - t:.0f} s", flush=True)
