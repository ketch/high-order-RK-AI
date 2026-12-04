"""Isolated point of the (11,18) family at prescribed parameters, to high precision (certifier18, 2026-12-04).

Notation as in refine_struct18.py. The structured family of the main design has dimension 5 and the parameters
P5 = (c_2, c_4, c_5, b_10, b_14) are local coordinates on it (tangent18.py). Given target values (rationals),
this script moves P5 from the values at a refined point to the targets in NSTEP equal steps (continuation),
solving at each step the system
   G = (3047 order conditions; design equations with the structure detected at the start point; P5 = targets)
by Newton's method on a square subsystem of 171 equations chosen once by QR with column pivoting of J^T (float64)
at the start point. The final point is checked on ALL equations of G. Output: the point (rkjit layout).
This is a numerical tool only; the proof does not use it.
Usage: python fixsolve.py IN OUT --target c2=3/8,c4=14/25,c5=18/25,b10=3/8,b14=3/25 [--dps 300] [--nstep 4]
"""
import argparse
import sys
import time
from fractions import Fraction

import numpy as np
import mpmath as mp
import scipy.linalg

sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
import refine_struct18 as R  # noqa: E402
from rkfast import Evaluator  # noqa: E402
from flint import arb_mat, ctx  # noqa: E402

PAR = {"c2": ("c", 1), "c3": ("c", 2), "c4": ("c", 3), "c5": ("c", 4), "c6": ("c", 5), "c7": ("c", 6),
       "b10": ("b", 9), "b12": ("b", 11), "b14": ("b", 13)}


def par_eval(x, name):
    kind, i = PAR[name]
    if kind == "c":
        return sum(x[R.IDX[(i, j)]] for j in range(i)), {R.IDX[(i, j)]: 1 for j in range(i)}
    return x[R.M + i], {R.M + i: 1}


def full_system(E, D, x, names, vals):
    r1, J1 = E.residual_jacobian(x)
    r2, J2 = D.evaluate(x)
    r3, J3 = [], np.empty((len(names), len(x)), dtype=object)
    J3[:] = mp.mpf(0)
    for k, (nm, v) in enumerate(zip(names, vals)):
        val, g = par_eval(x, nm)
        r3.append(val - v)
        for key, co in g.items():
            J3[k, key] = mp.mpf(co)
    return np.concatenate([r1, r2, np.array(r3, dtype=object)]), np.vstack([J1, J2, J3]), len(r1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inp")
    ap.add_argument("out")
    ap.add_argument("--target", required=True)
    ap.add_argument("--dps", type=int, default=300)
    ap.add_argument("--nstep", type=int, default=4)
    ap.add_argument("--o7", type=int, default=4)
    a = ap.parse_args()
    R.ORDER[6] = a.o7
    mp.mp.dps = a.dps
    tg = {}
    for item in a.target.split(","):
        k, v = item.split("=")
        tg[k] = Fraction(v)
    names = list(tg)
    x = np.array(R.load(a.inp), dtype=object)
    D = R.Design(x, "full", mp.mpf("1e-40"))
    E = Evaluator(R.S, 11, dtype=object, one=mp.mpf(1))
    start = [par_eval(x, nm)[0] for nm in names]
    goal = [mp.mpf(tg[nm].numerator) / tg[nm].denominator for nm in names]
    print("start", {nm: mp.nstr(v, 12) for nm, v in zip(names, start)}, "goal", {nm: str(tg[nm]) for nm in names},
          flush=True)
    rows = None
    for step in range(1, a.nstep + 1):
        mp.mp.dps = a.dps if step == a.nstep else 60          # continuation steps at 60 digits
        x = np.array([mp.mpf(v) for v in x], dtype=object)
        lam = mp.mpf(step) / a.nstep
        vals = [s0 + lam * (g - s0) for s0, g in zip(start, goal)]
        tol = mp.mpf(10) ** (-(a.dps - 25)) if step == a.nstep else mp.mpf(10) ** -45
        for it in range(30):
            t0 = time.time()
            r, J, nord = full_system(E, D, x, names, vals)
            rn = max(abs(v) for v in r)
            if rows is None:
                Jf = np.array([[float(v) for v in row] for row in J])
                _, _, perm = scipy.linalg.qr(Jf.T, pivoting=True, mode="economic")
                rows = sorted(perm[:len(x)])
                sv = np.linalg.svd(Jf[rows], compute_uv=False)
                print(f"square subsystem: {len(rows)} rows ({sum(1 for q in rows if q < nord)} order conditions); "
                      f"float singular values max {sv[0]:.2e} min {sv[-1]:.2e}", flush=True)
            rs = max(abs(r[q]) for q in rows)
            print(f"step {step} it {it}: max|G| {mp.nstr(rn, 3)} max|G_square| {mp.nstr(rs, 3)} "
                  f"({time.time() - t0:.0f} s)", flush=True)
            if rn < tol:
                break
            ctx.dps = mp.mp.dps
            Js = arb_mat([[J[q, m] for m in range(len(x))] for q in rows])
            dx = Js.solve(arb_mat([[r[q]] for q in rows]), algorithm="approx")
            x = np.array([x[m] - R.to_mpf(dx[m, 0].mid()) for m in range(len(x))], dtype=object)
        else:
            raise SystemExit("Newton did not converge")
    with open(a.out, "w") as f:
        f.write(f"# lob18 family point at {a.target}, {a.dps} digits, from {a.inp}; max|G| {mp.nstr(rn, 3)} "
                f"(all 3047 order conditions + design + parameters); rkjit layout\n")
        for v in x:
            f.write(mp.nstr(v, a.dps - 10) + "\n")
    print("written", a.out, flush=True)


if __name__ == "__main__":
    main()
