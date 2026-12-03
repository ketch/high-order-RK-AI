import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "..", "search"))
import numpy as np
from rkjit import TriJac
from rkjit2 import TriJacRev, TriJacSlots
def bench(fn, secs=1.0):
    fn(); n = 0; t0 = time.perf_counter()
    while time.perf_counter() - t0 < secs:
        fn(); n += 1
    return (time.perf_counter() - t0) / n * 1e3
s, p = int(sys.argv[1]), int(sys.argv[2])
x = 0.4 * np.sin(1.0 + np.arange(s * (s - 1) // 2 + s))
tj = TriJac(s, p); r0, J0 = (v.copy() for v in tj(x))
for name, ev in (("rkjit", tj), ("slots", TriJacSlots(s, p)), ("rev", TriJacRev(s, p))):
    r, J = ev(x)
    err = max(np.max(np.abs(r - r0)) / np.max(np.abs(r0)), np.max(np.abs(J - J0)) / np.max(np.abs(J0)))
    print(f"(s={s},p={p}) {name}: {bench(lambda: ev(x)):.3f} ms, rel err vs rkjit {err:.1e}", flush=True)
