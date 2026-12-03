"""Check a stored order-11 candidate with rkjit: weighted residuals gamma(t) b.Phi(t) - 1 for all trees of
order <= 11 and of order 12. Usage: python hi/verify_p11.py FILE [FILE ...]
File: one number per line, strict lower part of A row by row, then b (rkjit layout); '#' lines ignored."""
import sys
import numpy as np
sys.path.insert(0, ".")
from rkjit import TriJac, residual_fn

cache = {}
for fn in sys.argv[1:]:
    x = np.loadtxt(fn, comments="#")
    s = int(round((-1 + np.sqrt(1 + 8 * len(x))) / 2))
    assert s * (s - 1) // 2 + s == len(x), "length does not match an s-stage tableau"
    out = {}
    for p in (11, 12):
        if (s, p) not in cache:
            cache[(s, p)] = residual_fn(TriJac(s, p))
        out[p] = cache[(s, p)](x)
    r11, r12 = out[11], out[12]
    assert len(r11) == 3047 and len(r12) == 7813
    assert np.allclose(r12[:3047], r11, atol=1e-14, rtol=0), "tree order differs between p=11 and p=12"
    A = np.zeros((s, s)); A[np.tril_indices(s, -1)] = x[:s * (s - 1) // 2]; b = x[s * (s - 1) // 2:]
    print(f"{fn.split('/')[-1]}: s {s}  max|res| order<=11 {np.max(np.abs(r11)):.3e}  "
          f"max|res| order 12 trees {np.max(np.abs(r12[3047:])):.3e}  "
          f"max|A| {np.abs(A).max():.3g} max|b| {np.abs(b).max():.3g} sum b {b.sum():.15f}  "
          f"c min {A.sum(1).min():.4f} max {A.sum(1).max():.4f}", flush=True)
