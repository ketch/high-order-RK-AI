"""High-precision Gauss-Newton refinement of an explicit RK tableau onto its order-p solution set.

Usage: python3 refine_mp.py tableau.txt s p rank dps [iters] [out.txt]
  tableau.txt : lines 'a i j value' and 'b i value' (values in decimal)
  rank        : rank of the order-condition Jacobian at the solution (s(s+1)/2 - local dimension)
Each step is the minimum-norm Gauss-Newton step  dx = -V_r diag(1/lambda) V_r^T J^T r,
with (lambda, V_r) the top `rank` eigenpairs of J^T J. Quadratic convergence of max|r| is
the evidence that the point lies on a smooth solution set of that dimension. Exact Jacobian
from rkfast.Evaluator in mpmath (dtype=object).
"""
import sys
import time

import mpmath as mp
import numpy as np

from rkfast import Evaluator


def read_tableau(path, s):
    A = [[mp.mpf(0)] * s for _ in range(s)]
    b = [mp.mpf(0)] * s
    for line in open(path):
        t = line.split()
        if not t or t[0].startswith("#"):
            continue
        if t[0] == "a":
            A[int(t[1]) - 1][int(t[2]) - 1] = mp.mpf(t[3])
        elif t[0] == "b":
            b[int(t[1]) - 1] = mp.mpf(t[2])
    return A, b


def write_tableau(path, A, b, header, digits):
    s = len(b)
    with open(path, "w") as f:
        f.write(header)
        for i in range(s):
            for j in range(i):
                f.write(f"a {i + 1} {j + 1} {mp.nstr(A[i][j], digits, strip_zeros=False)}\n")
        for i in range(s):
            f.write(f"b {i + 1} {mp.nstr(b[i], digits, strip_zeros=False)}\n")


def main():
    path, s, p, rank, dps = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    iters = int(sys.argv[6]) if len(sys.argv) > 6 else 12
    out = sys.argv[7] if len(sys.argv) > 7 else None
    mp.mp.dps = dps
    A, b = read_tableau(path, s)
    il = np.tril_indices(s, -1)
    x = np.array([A[i][j] for i, j in zip(*il)] + b, dtype=object)
    E = Evaluator(s, p, dtype=object, one=mp.mpf(1))
    target = mp.mpf(10) ** (-(dps - 15))
    hist = []
    for it in range(iters):
        t0 = time.time()
        r, J = E.residual_jacobian(x)
        res = max(abs(v) for v in r)
        hist.append(res)
        print(f"iter {it}: max|r| = {mp.nstr(res, 3)}  ({time.time() - t0:.0f} s for r, J)", flush=True)
        if res < target:
            break
        G = mp.matrix((J.T @ J).tolist())
        g = mp.matrix((J.T @ r).tolist())
        ev, Q = mp.eigsy(G)
        order = sorted(range(len(ev)), key=lambda k: -abs(ev[k]))
        keep, drop = order[:rank], order[rank:]
        if it == 0 or it == iters - 1:
            print(f"   eigenvalue gap of J^T J: kept min {mp.nstr(abs(ev[keep[-1]]) / abs(ev[keep[0]]), 3)},"
                  f" dropped max {mp.nstr(abs(ev[drop[0]]) / abs(ev[keep[0]]), 3) if drop else '-'}", flush=True)
        dx = mp.matrix(len(x), 1)
        for k in keep:
            q = Q[:, k]
            coef = (q.T * g)[0] / ev[k]
            dx -= coef * q
        x = np.array([x[i] + dx[i] for i in range(len(x))], dtype=object)
        print(f"   |dx| = {mp.nstr(mp.norm(dx), 3)}  ({time.time() - t0:.0f} s)", flush=True)
    m = len(il[0])
    A2 = [[mp.mpf(0)] * s for _ in range(s)]
    for k, (i, j) in enumerate(zip(*il)):
        A2[i][j] = x[k]
    b2 = list(x[m:])
    if out:
        hdr = (f"# refined by refine_mp.py from {path}: s={s}, p={p}, rank={rank}, dps={dps}\n"
               f"# max weighted residual history: {' '.join(mp.nstr(h, 3) for h in hist)}\n")
        write_tableau(out, A2, b2, hdr, dps - 10)
        print(f"wrote {out}")


if __name__ == "__main__":
    main()
