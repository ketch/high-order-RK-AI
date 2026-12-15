"""Taylor (power series in h) test of a 769-stage tableau on coupled nonlinear systems, in arb.
Adapted from check A of order 60 (taylor.py there; own code).

Usage: python3 taylor100.py SOURCE PREC MAXDEG [--systems S1,S2,S3] [--perturb i j num/den]
SOURCE: a pickle written by ballrun.py (midpoints as (mantissa, exponent)) or a decimal tableau file
('a i j value' / 'b i value').  For y' = f(y), y(0) = y0, the exact solution has y_m = [h^{m-1}] f(y(h)) / m;
the method gives y1 = y0 + sum b_j k_j, k_j = h f(U_j), U_i = y0 + sum a_ij k_j.  Prints the scaled errors
|[h^m] (y1 - y)| / max(1, |[h^m] y|) for m = 1..MAXDEG.
Also prints the residuals of the eight order conditions of orders 1-4 (c = A1 computed from the data).
"""
import pickle
import sys
import time

from flint import arb, arb_mat, ctx, fmpq

from taylor_series import Var, system, Y0Q, q


def load(path, s=769):
    A = arb_mat(s, s)
    b = arb_mat(1, s)
    if path.endswith(".pkl"):
        d = pickle.load(open(path, "rb"))
        for i, r in enumerate(d["A"]):
            for j, (m, e) in enumerate(r):
                if m:
                    A[i, j] = arb(m) * arb(2) ** e
        for j, (m, e) in enumerate(d["b"]):
            b[0, j] = arb(m) * arb(2) ** e
    else:
        for line in open(path):
            p = line.split()
            if not p or p[0].startswith("#"):
                continue
            if p[0] == "a":
                A[int(p[1]) - 1, int(p[2]) - 1] = arb(p[3])
            else:
                b[0, int(p[1]) - 1] = arb(p[2])
    return A, b


def low_order(A, b, s):
    one = arb_mat([[1]] * s)
    c = A * one
    C = lambda v: arb_mat([[c[i, 0] * v[i, 0]] for i in range(s)])
    c2 = C(c)
    res = {"b.1 - 1": (b * one)[0, 0] - 1, "2 b.c - 1": 2 * (b * c)[0, 0] - 1,
           "3 b.c^2 - 1": 3 * (b * c2)[0, 0] - 1, "6 b.Ac - 1": 6 * (b * (A * c))[0, 0] - 1,
           "4 b.c^3 - 1": 4 * (b * C(c2))[0, 0] - 1, "8 b.(c o Ac) - 1": 8 * (b * C(A * c))[0, 0] - 1,
           "12 b.Ac^2 - 1": 12 * (b * (A * c2))[0, 0] - 1, "24 b.AAc - 1": 24 * (b * (A * (A * c)))[0, 0] - 1}
    for k, v in res.items():
        print("  %-18s %s" % (k, v.str(6)), flush=True)


def run(A, b, s, name, maxdeg):
    dim = 3
    y0 = [q(*t) for t in Y0Q[name]]
    ys = [Var() for _ in range(dim)]
    f = system(name, ys)
    for i in range(dim):
        ys[i].c.append(y0[i])
    for m in range(1, maxdeg + 1):
        vals = [f[i].coef(m - 1) / m for i in range(dim)]
        for i in range(dim):
            ys[i].c.append(vals[i])
    U = [[Var() for _ in range(dim)] for _ in range(s)]
    F = [system(name, U[i]) for i in range(s)]
    for i in range(s):
        for d in range(dim):
            U[i][d].c.append(y0[d])
    out = []
    for m in range(1, maxdeg + 1):
        K = arb_mat([[F[i][d].coef(m - 1) for d in range(dim)] for i in range(s)])
        Um = A * K
        for i in range(s):
            for d in range(dim):
                U[i][d].c.append(Um[i, d])
        y1 = b * K
        out.append(max(abs(y1[0, d] - ys[d].coef(m)) / max(arb(1), abs(ys[d].coef(m))) for d in range(dim)))
    return out


def main():
    args = sys.argv[1:]
    perturb = []
    while "--perturb" in args:
        k = args.index("--perturb")
        perturb.append((int(args[k + 1]), int(args[k + 2]), args[k + 3]))
        del args[k:k + 4]
    systems = ("S1", "S2", "S3")
    if "--systems" in args:
        k = args.index("--systems")
        systems = tuple(args[k + 1].split(","))
        del args[k:k + 2]
    path, prec, maxdeg = args[0], int(args[1]), int(args[2])
    ctx.prec = prec
    t0 = time.time()
    A, b = load(path)
    s = 769
    for i, j, d in perturb:
        nu, de = (d.split("/") + ["1"])[:2]
        A[i - 1, j - 1] += arb(fmpq(int(nu), int(de)))
    for i in range(s):
        for j in range(i, s):
            assert A[i, j] == 0, "not explicit"
    print("tableau", path, "prec", prec, "perturb", perturb, "(%.0fs to load)" % (time.time() - t0), flush=True)
    low_order(A, b, s)
    for name in systems:
        errs = run(A, b, s, name, maxdeg)
        upto = min(maxdeg, 100)
        first_bad = next((m + 1 for m, e in enumerate(errs) if not (e < arb("1e-60"))), None)
        print("%s: max scaled error over h^1..h^%d: %s; first degree with error >= 1e-60: %s; errors at h^%d..h^%d: %s  (%.0fs)"
              % (name, upto, max(errs[:upto], key=lambda e: e.upper()).str(3), first_bad,
                 max(1, maxdeg - 1), maxdeg, [e.str(5) for e in errs[-2:]], time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
