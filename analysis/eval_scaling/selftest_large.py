"""Check rkjit2 (slots, adjoint gradient) against rkjit.TriJac at large (s, p).
Usage: python3 selftest_large.py s p"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "..", "search"))
import numpy as np
from rkjit import TriJac
from rkjit2 import TriJacSlots, Grad
s, p = int(sys.argv[1]), int(sys.argv[2])
tj, sl, gr = TriJac(s, p), TriJacSlots(s, p), Grad(s, p)
rng = np.random.default_rng(3)
for _ in range(2):
    x = rng.uniform(-0.4, 0.4, s * (s - 1) // 2 + s)
    r0, J0 = (v.copy() for v in tj(x))
    r1, J1 = sl(x)
    f2, g2 = gr(x)
    g0 = J0.T @ r0
    e = [np.max(np.abs(r1 - r0)) / np.max(np.abs(r0)), np.max(np.abs(J1 - J0)) / np.max(np.abs(J0)),
         abs(f2 - 0.5 * r0 @ r0) / (0.5 * r0 @ r0), np.max(np.abs(g2 - g0)) / np.max(np.abs(g0))]
    print(f"(s={s},p={p}) rel err r {e[0]:.1e} J {e[1]:.1e} f {e[2]:.1e} grad {e[3]:.1e}; slots {sl.nslots}/{sl.T.n}")
    assert max(e) < 1e-11, e
print("ok")
