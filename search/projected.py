"""Move along the 5-dimensional family of 13-stage order-9 methods to make one stage unused.

Stage j (1-based) is unused when b_j = 0 and a_ij = 0 for all i > j. Deleting it then leaves a
12-stage method of order 9. On the solution manifold G = {x : r(x) = 0} (486 order conditions,
91 unknowns), we minimize
    phi_j(x) = b_j^2 + sum_{i>j} a_ij^2
by a projected Gauss-Newton method:
  1. tangent space at x: the right singular vectors of J(x) for its 91 - rank smallest singular
     values. The script fails fast if there is no clear rank gap;
  2. step: z = argmin || m + V_m z ||, where m = x[mask] are the stage-j entries and V_m is the
     tangent basis restricted to those entries; trial point x + alpha V z;
  3. retraction: Gauss-Newton with minimum-norm steps (pseudo-inverse of J) back to r = 0;
  4. accept if phi_j decreased after retraction, otherwise halve alpha.
Each step is also capped at length `cap` (a trust region).

Usage: python3 projected.py {khashin|moenius:K} j [maxsteps]
"""
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from rkorder import make_residual  # noqa: E402
from remove_stage import load_khashin, load_moenius, stage_mask, delete_stage, S, P  # noqa: E402
from rkorder import pack  # noqa: E402

TOL0 = 1e-12      # retraction tolerance, scaled by max(1, max|x|)^2


class Fail(Exception):
    pass


LAST = []   # [tag, last accepted point], saved if the run fails


def tr_step(Vm, m, radius):
    """Minimize ||m + Vm z|| subject to ||z|| <= radius (Levenberg-Marquardt / trust region)."""
    g = Vm.T @ m
    H = Vm.T @ Vm
    w, Q = np.linalg.eigh(H)
    gq = Q.T @ g

    def z_of(mu):
        return -Q @ (gq / (w + mu))
    if w.min() > 1e-14 * max(w.max(), 1e-300):
        z = z_of(0.0)
        if np.linalg.norm(z) <= radius:
            return z
    lo, hi = 1e-300, max(1.0, np.linalg.norm(g) / radius) * 10
    while np.linalg.norm(z_of(hi)) > radius:
        hi *= 10
    for _ in range(200):           # bisection on log(mu) so that ||z|| = radius
        mid = np.sqrt(lo * hi)
        if np.linalg.norm(z_of(mid)) > radius:
            lo = mid
        else:
            hi = mid
        if hi / lo < 1 + 1e-10:
            break
    return z_of(hi)


def main():
    src, j = sys.argv[1], int(sys.argv[2])
    maxsteps = int(sys.argv[3]) if len(sys.argv) > 3 else 400
    A, b = load_khashin() if src == "khashin" else load_moenius(int(src.split(":")[1]))
    x = pack(A, b)
    f, J, _ = make_residual(S, P)
    fun = lambda x: np.asarray(f(x))
    jac = lambda x: np.asarray(J(x))
    idx = stage_mask(j)

    def tol(y):
        return TOL0 * max(1.0, float(np.max(np.abs(y)))) ** 2

    def retract(y, maxit=30):
        t = tol(y)
        for _ in range(maxit):
            r = fun(y)
            if not np.all(np.isfinite(r)):
                return None
            if np.max(np.abs(r)) < t:
                return y
            dy = np.linalg.lstsq(jac(y), -r, rcond=1e-10)[0]
            y = y + dy
        return y if np.max(np.abs(fun(y))) < t else None

    def tangent(y):
        _, sv, Vt = np.linalg.svd(jac(y))
        ratios = sv[:-1] / np.maximum(sv[1:], 1e-300)
        k = int(np.argmax(ratios)) + 1          # numerical rank
        if ratios[k - 1] < 1e4:
            raise Fail(f"no clear rank gap: ratio {ratios[k - 1]:.1e}")
        return Vt[k:].T, k, ratios[k - 1]

    tag = f"{src.replace(':', '')}_j{j}"
    x0 = x
    x = retract(x)
    assert x is not None, "start point does not retract to the family"
    phi = float(np.sum(x[idx] ** 2))
    radius = 0.1
    print(f"src {src} stage {j}: start phi {phi:.3e}, max|stage j entry| {np.max(np.abs(x[idx])):.2e}, "
          f"start residual {np.max(np.abs(fun(x0))):.1e}", flush=True)
    t0 = time.time()
    history = []
    reason = "maxsteps"
    for step in range(maxsteps):
        V, rank, gap = tangent(x)
        Vm, m = V[idx], x[idx]
        z = tr_step(Vm, m, radius)
        pred = phi - float(np.sum((m + Vm @ z) ** 2))
        if pred <= 0:
            reason = "stationary (no predicted decrease)"
            break
        y = retract(x + V @ z)
        phin = float(np.sum(y[idx] ** 2)) if y is not None else np.inf
        rho = (phi - phin) / pred
        if phin < phi:
            x, phi = y, phin
            LAST[:] = [tag, x]
            history.append((step, phi, float(np.max(np.abs(x))), rank, float(np.linalg.norm(z)), gap))
            if rho > 0.75 and np.linalg.norm(z) > 0.99 * radius:
                radius = min(2 * radius, 5.0)
            elif rho < 0.25:
                radius /= 4
        else:
            radius /= 4
        if radius < 1e-12:
            reason = "trust radius below 1e-12"
            break
        if step % 20 == 0 or phi < 1e-20:
            print(f"  step {step:4d}: phi {phi:.3e}  max|stage j| {np.max(np.abs(x[idx])):.2e}  "
                  f"max|coef| {np.max(np.abs(x)):.2e}  rank {rank} gap {gap:.1e}  radius {radius:.1e}"
                  f"  rho {rho:.2f}  ({time.time() - t0:.0f} s)", flush=True)
        if phi < 1e-20:
            reason = "phi < 1e-20"
            break
    print(f"  stop: {reason}", flush=True)
    print(f"RESULT src {src} stage {j}: final phi {phi:.3e}, max|stage j| {np.max(np.abs(x[idx])):.2e}, "
          f"max|coef| {np.max(np.abs(x)):.2e}, steps {len(history)}", flush=True)
    np.save(os.path.join(HERE, "projected_out", f"final_{tag}.npy"), x)
    np.save(os.path.join(HERE, "projected_out", f"hist_{tag}.npy"), np.array(history))
    if phi < 1e-20:
        x12 = delete_stage(x, j)
        f12, _, _ = make_residual(S - 1, P)
        print(f"*** 12-stage candidate: max order-9 residual {np.max(np.abs(np.asarray(f12(x12)))):.2e}", flush=True)
        np.save(os.path.join(HERE, "projected_out", f"CANDIDATE12_{tag}.npy"), x12)


if __name__ == "__main__":
    try:
        main()
    except Fail as e:
        print(f"FAIL: {e}", flush=True)
        if LAST:
            np.save(os.path.join(HERE, "projected_out", f"failed_{LAST[0]}.npy"), LAST[1])
            print(f"last accepted point saved to projected_out/failed_{LAST[0]}.npy", flush=True)
        sys.exit(2)
