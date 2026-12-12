"""Check B: structure of the solutions written by search_b.py (one x per line after a '#' line).

Usage: python3 classify_b.py s FILE...
Prints for each solution: a_11, zero rows (max |a_ij| in the row < TOL), nodes with |c_i| < TOL,
zero diagonal entries, b_1, a_ss, c_s, b_s, and a summary of the end types.
"""
import sys
import numpy as np
from collections import Counter
TOL = 1e-5


def main():
    s = int(sys.argv[1])
    na = s * (s + 1) // 2
    summary = Counter()
    n = 0
    for fn in sys.argv[2:]:
        for line in open(fn):
            if line.startswith('#') or not line.strip():
                continue
            x = np.array([float(v) for v in line.split()])
            A = np.zeros((s, s)); k = 0
            for i in range(s):
                for j in range(i + 1):
                    A[i, j] = x[k]; k += 1
            b = x[na:]
            c = A.sum(1)
            zr = [i + 1 for i in range(s) if np.max(np.abs(A[i])) < TOL]
            zc = [i + 1 for i in range(s) if abs(c[i]) < TOL]
            zd = [i + 1 for i in range(s) if abs(A[i, i]) < TOL]
            expl1 = [i + 1 for i in range(s) if abs(A[i, i]) < TOL and abs(c[i] - 1) < TOL]
            n += 1
            key = (f"zero rows {zr}", f"nodes 0 {zc}", f"zero diag {zd}", f"explicit stages at node 1 {expl1}")
            summary[key] += 1
            print(f"{fn}: a11 {A[0,0]:.3g} zero rows {zr} nodes0 {zc} zero diag {zd} b1 {b[0]:.3e} "
                  f"ass {A[-1,-1]:.3e} cs {c[-1]:.6f} bs {b[-1]:.6f} max|x| {np.max(np.abs(x)):.3g}")
    print(f"\n{n} solutions; structure counts:")
    for k, v in summary.most_common():
        print(v, k)


if __name__ == "__main__":
    main()
