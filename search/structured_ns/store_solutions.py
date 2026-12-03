"""Write the (15,10) solutions of the structured calibration runs in the format of search/solutions/.

Usage: python3 store_solutions.py ns_dir scipy_dir outdir
Reads ns_dir/sol_nsgeo_stepanov15_p10_k{k}.txt and scipy_dir/sol_scipy_stepanov15_p10_k{k}.txt (the full
x: strict lower part of A row by row, then b), rechecks each with rkjit at order 10, and writes
outdir/s15_p10_structgeo_k{k}.txt and outdir/s15_p10_structscipy_k{k}.txt: '#' header lines, then one
number per line in the same x layout. Fails if any solution's max order-10 residual exceeds 1e-9.
"""
import glob
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from rkjit import TriJac, residual_fn  # noqa: E402

S, P = 15, 10
M = S * (S - 1) // 2


def main():
    nsdir, scdir, outdir = sys.argv[1:4]
    os.makedirs(outdir, exist_ok=True)
    f = residual_fn(TriJac(S, P))
    rows = []
    for src, tag, solver in [(nsdir, "nsgeo", "NonlinearSolve.jl LevenbergMarquardt (geodesic acceleration), maxiters 3000"),
                             (scdir, "scipy", "scipy least_squares method='lm' (MINPACK), max_nfev 2000")]:
        for path in sorted(glob.glob(os.path.join(src, f"sol_{tag}_stepanov15_p10_k*.txt"))):
            k = int(re.search(r"_k(\d+)\.txt$", path).group(1))
            x = np.array([float(v) for v in open(path).read().split()])
            assert len(x) == M + S, path
            r = f(x)
            A = np.zeros((S, S))
            A[np.tril_indices(S, -1)] = x[:M]
            b = x[M:]
            c = A.sum(1)
            d1 = np.max(np.abs(b @ A - b * (1 - c)))
            mx = np.max(np.abs(r))
            assert mx < 1e-9, f"{path}: order-10 residual {mx}"
            name = f"s15_p10_struct{'geo' if tag == 'nsgeo' else 'scipy'}_k{k}.txt"
            with open(os.path.join(outdir, name), "w") as o:
                o.write("# 15-stage explicit RK, order 10; float64\n")
                o.write(f"# source: search/structured_ns calibration, design stepanov15_p10 (structured2.py), "
                        f"start k={k} (System.random_start(default_rng([1, k]))), solver: {solver}\n")
                o.write(f"# rkjit max |gamma*b.Phi(t)-1| over |t|<=10: {mx:.3e}; max |D(1)|: {d1:.3e}; "
                        f"max|a_ij| {np.max(np.abs(A)):.3e}\n")
                o.write("# layout: strict lower part of A row by row (a21, a31, a32, ...), then b1..b15; one number per line\n")
                for v in x:
                    o.write(f"{float(v)!r}\n")   # plain Python float repr (17 significant digits); np.float64 repr is not a number
            rows.append((name, mx, d1, np.max(np.abs(A))))
    for name, mx, d1, am in rows:
        print(f"{name} order-10 residual {mx:.2e} D(1) {d1:.2e} max|a_ij| {am:.2e}")
    print(len(rows), "solutions written")


if __name__ == "__main__":
    main()
