"""Write a found method into search/solutions/ with a '#' header, after checking its order with rkjit.

Usage: python3 qs_store.py SOURCE NAME "HEADER LINE" [s p]
  SOURCE: .txt with x (one value per line: lower part of A row by row, then b), .npz with key y, or
          .npy holding x;
  NAME:   output file name in search/solutions/ (e.g. s13_p9_quadstruct_nsgeo_seed1001_402.txt);
  HEADER: one line describing source, design, solver and start.
Fails if the max weighted order residual is >= 1e-10 or the file already exists.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from rkjit import TriJac, residual_fn  # noqa: E402


def main():
    src, name, header = sys.argv[1], sys.argv[2], sys.argv[3]
    s, p = (int(v) for v in sys.argv[4:6]) if len(sys.argv) > 5 else (13, 9)
    if src.endswith(".npz"):
        x = np.load(src)["y"]
    elif src.endswith(".npy"):
        x = np.load(src)
    else:
        x = np.loadtxt(src)
    m = s * (s - 1) // 2
    assert x.shape == (m + s,), x.shape
    r = np.abs(residual_fn(TriJac(s, p))(x)).max()
    assert r < 1e-10, f"max order residual {r}"
    out = os.path.join(HERE, "solutions", name)
    assert not os.path.exists(out), f"{out} exists"
    A = np.zeros((s, s))
    A[np.tril_indices(s, -1)] = x[:m]
    b = x[m:]
    with open(out, "w") as f:
        f.write(f"# {s}-stage explicit RK, order {p} (numerical, double precision); "
                f"max |gamma*b.Phi-1| = {r:.2e} (rkjit)\n")
        f.write(f"# {header}\n")
        f.write("# lines: 'a i j value' and 'b i value'\n")
        for i in range(s):
            for j in range(i):
                if A[i, j] != 0.0:
                    f.write(f"a {i + 1} {j + 1} {float(A[i, j])!r}\n")
        for i in range(s):
            f.write(f"b {i + 1} {float(b[i])!r}\n")
    print(out, f"residual {r:.2e}", f"max|coef| {np.abs(x).max():.3g}")


if __name__ == "__main__":
    main()
