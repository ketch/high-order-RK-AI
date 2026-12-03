"""Move a point of a positive-dimensional order-p solution family to fixed rational parameter values.

Equations: all order conditions (weighted, trees of order <= p) plus linear constraints
    c_i = q_i (node constraints, c = A 1)   and   x_k = q_k (coordinate constraints).
With as many independent constraints as the local dimension, the solution is isolated and the
Jacobian has full rank; Gauss-Newton (normal equations, LU) then converges quadratically.
The targets are reached by continuation from the starting values in `nsteps` steps.

Usage: python3 fix_params.py in.txt out.txt s p dps nsteps SPEC [SPEC ...]
  SPEC: c<i>=<rational>  or  a<i>,<j>=<rational>  or  b<i>=<rational>
"""
import sys
from fractions import Fraction

import mpmath as mp
import numpy as np

from refine_mp import read_tableau, write_tableau
from rkfast import Evaluator


def main():
    inp, out, s, p, dps, nsteps = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
    specs = sys.argv[7:]
    mp.mp.dps = dps
    A, b = read_tableau(inp, s)
    il = np.tril_indices(s, -1)
    m = len(il[0])
    pos = {(i, j): k for k, (i, j) in enumerate(zip(*il))}
    x = np.array([A[i][j] for i, j in zip(*il)] + b, dtype=object)
    n = len(x)
    rows, targets, labels = [], [], []          # each constraint: coefficient row (sparse dict), target
    for sp in specs:
        lhs, rhs = sp.split("=")
        q = Fraction(rhs)
        if lhs[0] == "c":
            i = int(lhs[1:]) - 1
            rows.append({pos[(i, j)]: 1 for j in range(i)})
        elif lhs[0] == "a":
            i, j = (int(v) - 1 for v in lhs[1:].split(","))
            rows.append({pos[(i, j)]: 1})
        elif lhs[0] == "b":
            rows.append({m + int(lhs[1:]) - 1: 1})
        else:
            raise ValueError(sp)
        targets.append(mp.mpf(q.numerator) / q.denominator)
        labels.append(sp)
    start = [mp.fsum(x[k] * v for k, v in row.items()) for row in rows]
    E = Evaluator(s, p, dtype=object, one=mp.mpf(1))
    tol = mp.mpf(10) ** (-(dps - 20))
    for step in range(1, nsteps + 1):
        lam = mp.mpf(step) / nsteps
        tg = [st + lam * (t - st) for st, t in zip(start, targets)]
        for it in range(60):
            r, J = E.residual_jacobian(x)
            rc = [mp.fsum(x[k] * v for k, v in row.items()) - t for row, t in zip(rows, tg)]
            R = mp.matrix(list(r) + rc)
            Jc = mp.matrix(len(rows), n)
            for a, row in enumerate(rows):
                for k, v in row.items():
                    Jc[a, k] = v
            JJ = mp.matrix(J.tolist())
            Jf = mp.matrix(JJ.rows + Jc.rows, n)
            for i_ in range(JJ.rows):
                for j_ in range(n):
                    Jf[i_, j_] = JJ[i_, j_]
            for i_ in range(Jc.rows):
                for j_ in range(n):
                    Jf[JJ.rows + i_, j_] = Jc[i_, j_]
            res = max(abs(v) for v in R)
            if res < tol:
                break
            G = Jf.T * Jf
            dx = mp.lu_solve(G, Jf.T * R)
            x = np.array([x[k] - dx[k] for k in range(n)], dtype=object)
        print(f"step {step}/{nsteps}: {it} GN iterations, max residual {mp.nstr(res, 3)}", flush=True)
        if res >= tol:
            raise SystemExit("Gauss-Newton did not converge at this continuation step")
    # rank / conditioning of the final Jacobian (double precision is enough to see it)
    Jd = np.array([[float(v) for v in row] for row in Jf.tolist()])
    sv = np.linalg.svd(Jd, compute_uv=False)
    print(f"final Jacobian: smallest/largest singular value = {sv[-1] / sv[0]:.2e} (full rank {n})")
    A2 = [[mp.mpf(0)] * s for _ in range(s)]
    for k, (i, j) in enumerate(zip(*il)):
        A2[i][j] = x[k]
    b2 = list(x[m:])
    hdr = (f"# fix_params.py from {inp}: s={s} p={p} dps={dps}; fixed: {' '.join(labels)}\n"
           f"# final max residual (order conditions and constraints): {mp.nstr(res, 3)}\n")
    write_tableau(out, A2, b2, hdr, dps - 10)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
