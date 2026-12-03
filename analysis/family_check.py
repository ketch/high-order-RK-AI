"""Do two explicit RK methods of the same (order p, stages s) lie on one connected solution family?

Numerical test: walk from method X toward method T inside the solution set of the order conditions,
V = {x : r(x) = 0}, x = (strict lower part of A row by row, then b), c = A 1 (rkjit layout).
Each step moves along the projection of (T - x) onto the null space of the Jacobian (the tangent
space of V at x) and then returns to V with min-norm Gauss-Newton corrections. Reaching T means X
and T are joined by a path in V (same family, to the tolerance of the walk). Stopping at a point
where the tangent projection of (T - x) vanishes means a local minimum of the distance to T on V:
the test is then inconclusive, and the reverse walk (from T to X) is the second try.

Also reports the local dimension of V (columns minus numerical rank of the Jacobian) with the
singular-value gap used for the rank decision. Fail-fast: a rank decision with a gap below 1e4 is
reported as unresolved.

Usage:
    python3 family_check.py s p target.txt x1.txt [x2.txt ...]    # files: one number per line
When the greedy walk is stuck, a random detour inside V (40 random tangent steps) is taken from the
stuck point and the walk is retried, up to 15 times per direction.
    target 'stepanov' loads data/stepanov15_order10.txt
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(ROOT, "search"))
from rkjit import TriJac  # noqa: E402

GAPMIN = 1e4


def load_stepanov():
    sys.path.insert(0, ROOT)
    import verify_stepanov15 as V
    _, _, _, cn, bn, An = V.load(os.path.join(ROOT, "data", "stepanov15_order10.txt"))
    s = 15
    x = [float(An[i][j]) for i in range(s) for j in range(i)] + [float(v) for v in bn]
    return np.array(x)


class Walker:
    def __init__(self, s, p):
        self.tj = TriJac(s, p)

    def rj(self, x):
        r, J = self.tj(x)
        return r.copy(), J.copy()

    def newton(self, x, tol=1e-12, maxit=25):
        for _ in range(maxit):
            r, J = self.rj(x)
            nr = np.abs(r).max()
            if nr < tol:
                return x, nr, True
            x = x + np.linalg.lstsq(J, -r, rcond=None)[0]
        nr = np.abs(self.rj(x)[0]).max()
        return x, nr, nr < tol

    def tangent(self, x):
        _, J = self.rj(x)
        assert J.shape[0] >= J.shape[1], "more unknowns than conditions: Vt would be incomplete"
        _, S, Vt = np.linalg.svd(J, full_matrices=False)   # Vt is n x n since rows >= columns
        # rank: largest ratio S[k-1]/S[k] among singular values below 1e-6 * S[0]
        n = J.shape[1]
        Sx = np.concatenate([S, np.zeros(n - len(S))]) if len(S) < n else S
        best, rank = 0.0, n
        for k in range(1, n):
            if Sx[k] < 1e-6 * Sx[0]:
                ratio = Sx[k - 1] / max(Sx[k], 1e-300)
                if ratio > best:
                    best, rank = ratio, k
        return Vt[rank:].T, n - rank, best, Sx[rank - 1], (Sx[rank] if rank < n else 0.0)

    def walk(self, x0, T, hmax=0.05, maxsteps=20000):
        x = x0.copy()
        h = hmax
        maxcoef = np.abs(x).max()
        for it in range(maxsteps):
            d = T - x
            dist = np.linalg.norm(d)
            if dist < 1e-8:
                return dict(result="reached", steps=it, dist=dist, maxcoef=maxcoef)
            N, dim, gap, _, _ = self.tangent(x)
            if dist < h:
                step = d
            else:
                t = N @ (N.T @ d)
                nt = np.linalg.norm(t)
                if nt < 1e-4 * dist:
                    return dict(result="stuck", steps=it, dist=dist, maxcoef=maxcoef, dim=dim, x=x)
                step = t * min(1.0, h / nt)
            xn, res, ok = self.newton(x + step)
            if not ok or np.linalg.norm(xn - (x + step)) > 0.5 * max(h, 1e-3):
                h /= 2
                if h < 1e-7:
                    return dict(result="failed", steps=it, dist=dist, maxcoef=maxcoef, x=x)
                continue
            x = xn
            maxcoef = max(maxcoef, np.abs(x).max())
            h = min(1.5 * h, hmax)
        return dict(result="maxsteps", steps=maxsteps, dist=np.linalg.norm(T - x), maxcoef=maxcoef,
                    x=x)

    def detour(self, x, rng, nsteps=40, h=0.05):
        """Random walk inside V: nsteps random unit tangent directions of length h."""
        for _ in range(nsteps):
            N = self.tangent(x)[0]
            t = N @ rng.standard_normal(N.shape[1])
            xn, _, ok = self.newton(x + h * t / np.linalg.norm(t))
            if ok:
                x = xn
        return x

    def connect(self, x0, T, rng, restarts=15):
        """Greedy walk toward T; when stuck, take a random detour from the stuck point and retry."""
        x, best, log = x0, np.linalg.norm(T - x0), []
        for k in range(restarts + 1):
            w = self.walk(x, T)
            log.append(f"{w['result']}@{w['dist']:.3g}")
            best = min(best, w["dist"])
            if w["result"] == "reached":
                return dict(result="reached", tries=k + 1, log=" ".join(log))
            x = self.detour(w["x"], rng)
        return dict(result="not reached", best=best, log=" ".join(log))


def loadx(path):
    if path == "stepanov":
        return load_stepanov()
    return np.array([float(v) for v in open(path).read().split()])


def main():
    s, p = int(sys.argv[1]), int(sys.argv[2])
    W = Walker(s, p)
    T, _, ok = W.newton(loadx(sys.argv[3]))
    assert ok, "target does not polish to an order-p method"
    _, dT, gT, lo, hi = W.tangent(T)
    print(f"target {sys.argv[3]}: local dim {dT} (gap {gT:.1e}: {lo:.1e} / {hi:.1e})", flush=True)
    for path in sys.argv[4:]:
        x, res, ok = W.newton(loadx(path))
        if not ok:
            print(f"{path}: does not polish (residual {res:.1e}); skipped", flush=True)
            continue
        _, dx, gx, lo, hi = W.tangent(x)
        tag = "" if gx >= GAPMIN else "  RANK UNRESOLVED"
        rng = np.random.default_rng(abs(hash(os.path.basename(path))) % 2**32)
        fwd = W.connect(x, T, rng)
        out = (f"{os.path.basename(path)}: res {res:.1e} dim {dx} gap {gx:.1e}{tag} "
               f"maxcoef {np.abs(x).max():.2f} dist {np.linalg.norm(x - T):.3g} | to target: {fwd}")
        if fwd["result"] != "reached":
            bwd = W.connect(T, x, rng)
            out += f" | from target: {bwd}"
        print(out, flush=True)


if __name__ == "__main__":
    main()
