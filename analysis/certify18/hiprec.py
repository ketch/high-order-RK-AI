"""Raise the precision of a fixsolve.py point by chord iterations (certifier18, 2026-12-04).

Notation and system G as in fixsolve.py (order conditions, design equations with the structure detected at the
point, parameters fixed at rationals). The Jacobian J0 of a square subsystem (171 rows, chosen by QR with column
pivoting of J^T in float64) is computed once at the input precision; then x <- x - J0^{-1} G_sq(x) at the target
precision with residual-only evaluations (each iteration gains about as many digits as the input point has).
The final point is checked on ALL equations of G. Numerical tool only.
Usage: python hiprec.py IN OUT --target c2=11/30,... --dps 1200 [--dps0 300]
"""
import argparse
import sys
import time
from fractions import Fraction

import numpy as np
import mpmath as mp
import scipy.linalg
from flint import arb_mat, arb, ctx

sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
import refine_struct18 as R  # noqa: E402
from rkfast import Evaluator  # noqa: E402
from fixsolve import full_system, par_eval  # noqa: E402


def residual_only(E, D, x, names, vals):
    r1 = E.residual(x)
    r2, _ = D.evaluate(x)
    r3 = [par_eval(x, nm)[0] - v for nm, v in zip(names, vals)]
    return np.concatenate([np.asarray(r1, dtype=object), r2, np.array(r3, dtype=object)])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inp")
    ap.add_argument("out")
    ap.add_argument("--target", required=True)
    ap.add_argument("--dps", type=int, default=1200)
    ap.add_argument("--dps0", type=int, default=300)
    ap.add_argument("--o7", type=int, default=4)
    a = ap.parse_args()
    R.ORDER[6] = a.o7
    tg = {}
    for item in a.target.split(","):
        k, v = item.split("=")
        tg[k] = Fraction(v)
    names = list(tg)
    mp.mp.dps = a.dps0
    x = np.array(R.load(a.inp), dtype=object)
    D = R.Design(x, "full", mp.mpf("1e-40"))
    E = Evaluator(R.S, 11, dtype=object, one=mp.mpf(1))
    vals = [mp.mpf(tg[nm].numerator) / tg[nm].denominator for nm in names]
    t0 = time.time()
    r, J, nord = full_system(E, D, x, names, vals)
    print(f"input: max|G| {mp.nstr(max(abs(v) for v in r), 3)} ({time.time() - t0:.0f} s)", flush=True)
    Jf = np.array([[float(v) for v in row] for row in J])
    _, _, perm = scipy.linalg.qr(Jf.T, pivoting=True, mode="economic")
    rows = sorted(perm[:len(x)])
    mp.mp.dps = a.dps
    ctx.dps = a.dps
    x = np.array([mp.mpf(v) for v in x], dtype=object)
    D = R.Design(x, "full", mp.mpf("1e-40"))       # rebuilt: its Lobatto nodes/weights at the new precision
    vals = [mp.mpf(tg[nm].numerator) / tg[nm].denominator for nm in names]
    J0 = arb_mat([[J[q, m] for m in range(len(x))] for q in rows])
    for it in range(40):
        t0 = time.time()
        r = residual_only(E, D, x, names, vals)
        rn = max(abs(v) for v in r)
        print(f"it {it}: max|G| {mp.nstr(rn, 3)} ({time.time() - t0:.0f} s)", flush=True)
        if rn < mp.mpf(10) ** (-(a.dps - 25)):
            break
        dx = J0.solve(arb_mat([[r[q]] for q in rows]), algorithm="approx")
        x = np.array([x[m] - R.to_mpf(dx[m, 0].mid()) for m in range(len(x))], dtype=object)
    else:
        raise SystemExit("chord iteration did not converge")
    with open(a.out, "w") as f:
        f.write(f"# lob18 family point at {a.target}, {a.dps} digits (chord iterations from {a.inp}); "
                f"max|G| {mp.nstr(rn, 3)} (all 3047 order conditions + design + parameters); rkjit layout\n")
        for v in x:
            f.write(mp.nstr(v, a.dps - 10) + "\n")
    print("written", a.out, flush=True)


if __name__ == "__main__":
    main()
