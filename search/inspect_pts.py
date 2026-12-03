"""Inspect final points of hp_projected.py runs: the smallest singular values of J (from exact
J^T J at 320 bits), the nodes c, the weights b, the largest entry of each row of A, the closest pair
of nodes and the smallest weight.

Usage: python3 inspect_pts.py TAG [TAG ...]   (reads hp_out/x_TAG.npy, e.g. TAG = khashin_j9_trunc)
"""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np, mpmath as mp
import hp_projected as hp
fp = hp.FP(320); mp.mp.dps = 110
for tag in sys.argv[1:]:
    x = np.array([int(s) for s in np.load(os.path.join(HERE, "hp_out", f"x_{tag}.npy"))], dtype=object)
    r, J = hp.residual_and_jacobian(fp, x)
    sv = hp.singular_values(fp, J)
    xf = hp.to_float(fp, x)
    A = np.zeros((13, 13)); A[hp.IL] = xf[:78]; b = xf[78:]; c = A.sum(1)
    print(f"== {tag}: max|r| 2^{max(abs(int(v)) for v in r).bit_length() - fp.bits}")
    print("  smallest 9 sv:", " ".join(mp.nstr(v, 3) for v in sv[:9]))
    print("  c:", np.array2string(c, precision=4, max_line_width=200))
    print("  b:", np.array2string(b, precision=4, max_line_width=200))
    print("  max|a| per row:", np.array2string(np.abs(A).max(1), precision=3, max_line_width=200))
    o = np.argsort(c); d = np.diff(c[o]); k = np.argmin(d)
    print(f"  closest nodes: stages {o[k]+1},{o[k+1]+1}  |c diff| {d[k]:.3e};  min |b_i| {np.min(np.abs(b)):.3e} at stage {np.argmin(np.abs(b))+1}")
