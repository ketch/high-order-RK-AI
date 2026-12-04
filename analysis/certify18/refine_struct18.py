"""Structured high-precision refinement of a lob18 method on the exact design (certifier18, 2026-12-04;
adapted from analysis/certify19/refine_struct.py).

Notation (as in structure.py): c = A 1; q_k = A c^(k-1) - c^k/k; d_n = (b o c^n)^T A - b o (1-c^(n+1))/(n+1).
Unknowns: the full tableau x (rkjit layout: strict lower A row by row, then b; 190 numbers for s = 19).
Equations G(x) = 0:
  - all 3047 order conditions of order <= 11 (gamma(t) b^T Phi(t) - 1, search/rkfast.py Evaluator);
  - design (lob18_p11_o12333{4|3}_q4444444455_seq4511223345_u01): interior nodes and c_18 = 1 at the exact
    7-point Lobatto nodes; b_i = 0 for the
    unweighted stages; b_1, b_16..b_19 the Lobatto weights; b_12 + b_13 = w_1, b_14 + b_15 = w_2;
    stage order per row (q_k(i) = 0, 2 <= k <= order(i)); D(1) (d_0 = 0, all columns);
  - mode 'full' adds the structure detected at the starting point (|value| < --tol): zero entries a_ij,
    zero D-defects d_n(j) (n = 1..6), zero cluster sums of d_n (n = 1..6), extra stage order.
Rank-truncated Gauss-Newton (pseudo-inverse of J^T J, eigenvalues below rel. 10^-thr dropped).
At the end: rank of J, family dimension = 190 - rank, the spectrum around the cut, and the rank of the
projection of the tangent space onto the parameters c_2..c_8, b_12, b_14.
Usage: python -u refine_struct.py IN OUT --dps 110 --mode full --tol 1e-8 --thr 60 --steps 8
"""
import argparse
import sys
import time

import numpy as np
import mpmath as mp

sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from rkfast import Evaluator  # noqa: E402
from flint import arb, arb_mat, ctx  # noqa: E402


def to_mpf(a):
    """midpoint of an arb as an mpmath mpf (exact)."""
    man, ex = a.mid().man_exp()
    return mp.mpf((int(man), int(ex)))

S = 18
M = S * (S - 1) // 2
IL = [(i, j) for i in range(S) for j in range(i)]
IDX = {ij: k for k, ij in enumerate(IL)}
CLUSTERS = [(10, 11), (12, 13), (14, 15), (8, 16), (9, 17)]          # 1-based
NODE_LABEL = {8: 4, 9: 5, 10: 1, 11: 1, 12: 2, 13: 2, 14: 3, 15: 3, 16: 4, 17: 5, 18: 6}
ORDER = [0, 1, 2, 3, 3, 3, 4] + [4] * 8 + [5] * 3                     # design stage order, rows 1..18 (main)


def lobatto7():
    r = mp.sqrt(15)
    xs = [mp.mpf(-1), -mp.sqrt((15 + 2 * r) / 33), -mp.sqrt((15 - 2 * r) / 33), mp.mpf(0),
          mp.sqrt((15 - 2 * r) / 33), mp.sqrt((15 + 2 * r) / 33), mp.mpf(1)]
    w = [mp.mpf(2) / (42 * mp.legendre(6, x) ** 2) for x in xs]
    th = [(1 + x) / 2 for x in xs]
    wt = [v / 2 for v in w]
    assert abs(sum(wt) - 1) < mp.mpf(10) ** (-mp.mp.dps + 10)
    return th, wt


def load(path):
    return [mp.mpf(l.split()[0]) for l in open(path) if l.strip() and not l.startswith("#")]


def unpack(x):
    A = [[mp.mpf(0)] * S for _ in range(S)]
    for k, (i, j) in enumerate(IL):
        A[i][j] = x[k]
    return A, list(x[M:])


class Design:
    """Design equations as (value, sparse gradient) pairs; the gradients are exact (hand-derived)."""

    def __init__(self, x0, mode, tol):
        self.th, self.w = lobatto7()
        self.eqs = []                        # list of (kind, args)
        for i, l in NODE_LABEL.items():
            self.eqs.append(("node", (i - 1, self.th[l])))
        bval = {0: self.w[0], 15: self.w[4], 16: self.w[5], 17: self.w[6]}
        for i in range(1, 9):
            bval[i] = mp.mpf(0)
        for i, v in bval.items():
            self.eqs.append(("bfix", (i, v)))
        self.eqs.append(("bsum", ((9, 10), self.w[1])))
        self.eqs.append(("bsum", ((11, 12), self.w[2])))
        self.eqs.append(("bsum", ((13, 14), self.w[3])))
        order = list(ORDER)
        if mode == "full":
            A, b = unpack(x0)
            c = [sum(r) for r in A]
            for i in range(1, S):
                k = order[i] + 1
                while k <= 8 and abs(self.qval(A, c, i, k)) < tol:
                    k += 1
                order[i] = k - 1
            self.near = []                   # structure candidates with tol <= |value| < 1e-3 (gap check)
            for (i, j) in IL:
                if abs(A[i][j]) < tol:
                    self.eqs.append(("zero", (i, j)))
                elif abs(A[i][j]) < 1e-3:
                    self.near.append((f"a{i + 1},{j + 1}", A[i][j]))
        for i in range(1, S):
            for k in range(2, order[i] + 1):
                self.eqs.append(("q", (i, k)))
        for j in range(S - 1):
            self.eqs.append(("d", (0, (j,))))
        if mode == "full":
            A, b = unpack(x0)
            for n in range(1, 7):
                for j in range(S - 1):
                    if abs(self.dval(A, b, n, (j,))) < tol:
                        self.eqs.append(("d", (n, (j,))))
                for cl in CLUSTERS:
                    js = tuple(m - 1 for m in cl)
                    if abs(self.dval(A, b, n, js)) < tol:
                        self.eqs.append(("d", (n, js)))
                    elif abs(self.dval(A, b, n, js)) < 1e-3:
                        self.near.append((f"d{n}{cl}", self.dval(A, b, n, js)))
                for j in range(S - 1):
                    v = self.dval(A, b, n, (j,))
                    if tol <= abs(v) < 1e-3:
                        self.near.append((f"d{n}({j + 1})", v))
        self.order = order

    @staticmethod
    def qval(A, c, i, k):
        return sum(A[i][j] * c[j] ** (k - 1) for j in range(i)) - c[i] ** k / k

    @staticmethod
    def dval(A, b, n, js):
        c = [sum(r) for r in A]
        return sum(sum(b[i] * c[i] ** n * A[i][j] for i in range(j + 1, S))
                   - b[j] * (1 - c[j] ** (n + 1)) / (n + 1) for j in js)

    def evaluate(self, x):
        A, b = unpack(x)
        c = [sum(r) for r in A]
        vals, rows = [], []
        for kind, a in self.eqs:
            g = {}
            if kind == "node":
                i, t = a
                v = c[i] - t
                for j in range(i):
                    g[IDX[(i, j)]] = mp.mpf(1)
            elif kind == "bfix":
                i, t = a
                v = b[i] - t
                g[M + i] = mp.mpf(1)
            elif kind == "bsum":
                (i1, i2), t = a
                v = b[i1] + b[i2] - t
                g[M + i1] = mp.mpf(1)
                g[M + i2] = mp.mpf(1)
            elif kind == "zero":
                i, j = a
                v = A[i][j]
                g[IDX[(i, j)]] = mp.mpf(1)
            elif kind == "q":
                i, k = a
                v = self.qval(A, c, i, k)
                for j in range(i):
                    key = IDX[(i, j)]
                    g[key] = g.get(key, 0) + c[j] ** (k - 1) - c[i] ** (k - 1)
                    if k >= 2 and A[i][j] != 0:
                        coef = A[i][j] * (k - 1) * c[j] ** (k - 2)
                        for m in range(j):
                            key = IDX[(j, m)]
                            g[key] = g.get(key, 0) + coef
            elif kind == "d":
                n, js = a
                v = self.dval(A, b, n, js)
                for j in js:
                    for i in range(j + 1, S):
                        g[M + i] = g.get(M + i, 0) + c[i] ** n * A[i][j]
                        key = IDX[(i, j)]
                        g[key] = g.get(key, 0) + b[i] * c[i] ** n
                        if n >= 1 and b[i] != 0:
                            coef = b[i] * n * c[i] ** (n - 1) * A[i][j]
                            for m in range(i):
                                key = IDX[(i, m)]
                                g[key] = g.get(key, 0) + coef
                    g[M + j] = g.get(M + j, 0) - (1 - c[j] ** (n + 1)) / (n + 1)
                    if b[j] != 0:
                        coef = b[j] * c[j] ** n
                        for m in range(j):
                            key = IDX[(j, m)]
                            g[key] = g.get(key, 0) + coef
            vals.append(v)
            rows.append(g)
        J = np.empty((len(vals), M + S), dtype=object)
        J[:] = mp.mpf(0)
        for r, g in enumerate(rows):
            for key, v in g.items():
                J[r, key] = v
        return np.array(vals, dtype=object), J


def check_gradients(D, x):
    """Directional finite-difference check of the design Jacobian (used once, at low cost)."""
    v0, J = D.evaluate(x)
    rng = np.random.default_rng(1)
    dvec = np.array([mp.mpf(float(t)) for t in rng.standard_normal(len(x))], dtype=object)
    h = mp.mpf(10) ** (-mp.mp.dps // 3)
    v1, _ = D.evaluate(x + h * dvec)
    err = max(abs((v1[r] - v0[r]) / h - sum(J[r, k] * dvec[k] for k in range(len(x)))) for r in range(len(v0)))
    return err


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inp")
    ap.add_argument("out")
    ap.add_argument("--dps", type=int, default=110)
    ap.add_argument("--mode", default="full")
    ap.add_argument("--tol", type=float, default=1e-8)
    ap.add_argument("--thr", type=int, default=60)
    ap.add_argument("--steps", type=int, default=8)
    ap.add_argument("--o7", type=int, default=4, help="stage order of stage 7 (4: main design, 3: o123333)")
    args = ap.parse_args()
    ORDER[6] = args.o7
    mp.mp.dps = args.dps
    ctx.dps = args.dps
    x = np.array(load(args.inp), dtype=object)
    assert len(x) == M + S
    x0 = x.copy()
    D = Design(x, args.mode, mp.mpf(args.tol))
    kinds = {}
    for k, a in D.eqs:
        kinds[k] = kinds.get(k, 0) + 1
    print("design equations:", len(D.eqs), kinds, flush=True)
    print("stage order per row:", D.order, flush=True)
    print("zero a_ij:", [(i + 1, j + 1) for k, (i, j) in D.eqs if k == "zero"], flush=True)
    print("D-defect equations (n, columns 1-based):",
          [(a[0], tuple(j + 1 for j in a[1])) for k, a in D.eqs if k == "d"], flush=True)
    if args.mode == "full":
        print("near-structure values in [tol, 1e-3):", [(l, mp.nstr(v, 3)) for l, v in D.near], flush=True)
    print("gradient check (finite differences):", mp.nstr(check_gradients(D, x), 3), flush=True)
    E = Evaluator(S, 11, dtype=object, one=mp.mpf(1))
    for it in range(args.steps + 1):
        t0 = time.time()
        r1, J1 = E.residual_jacobian(x)
        r2, J2 = D.evaluate(x)
        r = np.concatenate([r1, r2])
        J = np.vstack([J1, J2])
        rn1 = max(abs(v) for v in r1)
        rn2 = max(abs(v) for v in r2)
        print(f"step {it}: max|order res| {mp.nstr(rn1, 3)} max|design res| {mp.nstr(rn2, 3)} "
              f"moved {mp.nstr(max(abs(a - b) for a, b in zip(x, x0)), 3)} ({time.time() - t0:.0f} s eval)",
              flush=True)
        rn = max(rn1, rn2)
        done = rn < mp.mpf(10) ** (-(args.dps - 15))
        if it == args.steps or done:
            break
        # Levenberg-Marquardt step (H + mu I) dx = J^T r in Arb (python-flint), mu = max((100|r|)^2, |H| 10^-thr):
        # directions with singular value well below 100|r| are damped (not determined at this accuracy).
        Ja = arb_mat(J.tolist())
        H = (Ja.transpose() * Ja).mid()
        g = (Ja.transpose() * arb_mat([[v] for v in r])).mid()
        hn = max(abs(H[i, i]) for i in range(H.nrows()))
        mu = max(arb(mp.nstr((100 * rn) ** 2, 30)), hn * arb(10) ** (-args.thr))
        for i in range(H.nrows()):
            H[i, i] += mu
        dx = H.solve(g, algorithm="approx")
        x = np.array([x[j] - to_mpf(dx[j, 0]) for j in range(len(x))], dtype=object)
        print(f"   LM step, mu {mp.nstr(to_mpf(mu.mid()), 3)} ({time.time() - t0:.0f} s)", flush=True)
    # spectrum at the final point: eigenvalues of J^T J at 60 digits, cut at 1e-50 relative (singular
    # values 1e-25 relative; the null ones are ~|r|), rank, family dimension, tangent space
    dps0 = mp.mp.dps
    mp.mp.dps = 60
    Ja = arb_mat(J.tolist())
    Hm = (Ja.transpose() * Ja).mid()
    H = mp.matrix([[to_mpf(Hm[i, j]) for j in range(Hm.ncols())] for i in range(Hm.nrows())])
    ev, Q = mp.eigsy(H)
    order = sorted(range(len(ev)), key=lambda i: -abs(ev[i]))
    e = [abs(ev[i]) for i in order]
    kthr = sum(1 for v in e if v > e[0] * mp.mpf(10) ** (-50))    # singular values > 1e-25 relative
    ratios = [e[i] / e[i + 1] if e[i + 1] > 0 else mp.inf for i in range(len(e) - 1)]
    k = max(range(len(ratios)), key=lambda i: ratios[i]) + 1       # rank at the largest gap
    print(f"rank at the threshold 1e-25: {kthr}; rank at the largest gap: {k} "
          f"(gap factor {mp.nstr(mp.sqrt(ratios[k - 1]), 3)})", flush=True)
    print(f"final: rank {k} (family dimension {len(x) - k}); singular values around the cut: "
          + " ".join(mp.nstr(mp.sqrt(v), 2) for v in e[max(0, k - 8):k]) + " | "
          + " ".join(mp.nstr(mp.sqrt(v), 2) for v in e[k:k + 4]), flush=True)
    print("smallest kept singular values / largest:", mp.nstr(mp.sqrt(e[k - 1] / e[0]), 3), flush=True)
    # tangent space and parameters c_2..c_7 (rows 2..7), b_10, b_12, b_14
    N = [[Q[j, i] for i in order[k:]] for j in range(len(x))]
    par = []
    for i in range(1, 7):
        par.append([sum(N[IDX[(i, j)]][t] for j in range(i)) for t in range(len(order) - k)])
    par.append(N[M + 9])
    par.append(N[M + 11])
    par.append(N[M + 13])
    if len(order) - k > 0:
        P = mp.matrix(par)
        sv = mp.svd_r(P, compute_uv=False)
        print("tangent space projected on (c_2..c_7, b_10, b_12, b_14): singular values",
              " ".join(mp.nstr(v, 3) for v in sv), flush=True)
    mp.mp.dps = dps0
    with open(args.out, "w") as f:
        f.write(f"# lob18 point refined on the exact design ({args.mode} structure), {args.dps} digits, from "
                f"{args.inp}\n# max|order res| {mp.nstr(rn1, 3)}, max|design res| {mp.nstr(rn2, 3)}, "
                f"rank {k}, family dimension {len(x) - k}; rkjit layout\n")
        for v in x:
            f.write(mp.nstr(v, args.dps - 5) + "\n")


if __name__ == "__main__":
    main()
