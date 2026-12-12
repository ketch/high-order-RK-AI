"""Check B: random-start least-squares search for s-stage DIRK methods of order p with a_11 fixed (own code).

Unknowns x: lower triangle of A including the diagonal, by rows (a11, a21, a22, a31, ...), then b.
Residuals: r(t) = gamma(t) * b.Phi(t) - 1 for all rooted trees with |t| <= p.
Jacobian: forward mode over the trees (numba), exact.
Solver: MINPACK Levenberg-Marquardt through scipy.optimize.least_squares(method='lm'), a_11 removed from
the free variables and held at the given value.

Usage: python3 search_b.py s p a11 nstart seed tlimit_seconds outprefix
Writes outprefix.log (one line per start) and outprefix.sol (one line per success: full x).
Success: ||r||_2 < 1e-10 and max|x| < 1e3.
"""
import sys, time
import numpy as np
from numba import njit
from scipy.optimize import least_squares
from trees_b import build_trees


def tables(p):
    trees, gam, by_order = build_trees(p)
    nt = len(trees)
    off = np.zeros(nt + 1, np.int64)
    ch = []
    for k, (o, c) in enumerate(trees):
        ch.extend(c)
        off[k + 1] = len(ch)
    return np.array(ch, np.int64), off, np.array(gam, np.float64)


@njit(cache=True)
def eval_rj(x, s, ch, off, gam, want_jac):
    na = s * (s + 1) // 2
    n = na + s
    nt = gam.shape[0]
    A = np.zeros((s, s))
    idx = np.zeros((s, s), np.int64)
    k = 0
    for i in range(s):
        for j in range(i + 1):
            A[i, j] = x[k]
            idx[i, j] = k
            k += 1
    b = x[na:]
    g = np.ones((nt, s))
    u = np.zeros((nt, s))
    dg = np.zeros((nt, s, na))
    du = np.zeros((nt, s, na))
    r = np.zeros(nt)
    J = np.zeros((nt, n))
    for t in range(nt):
        # g(t) = prod over children of u(child)
        for q in range(off[t], off[t + 1]):
            c = ch[q]
            for i in range(s):
                if want_jac:
                    for m in range(na):
                        dg[t, i, m] = dg[t, i, m] * u[c, i] + g[t, i] * du[c, i, m]
                g[t, i] *= u[c, i]
        # u(t) = A g(t)
        for i in range(s):
            acc = 0.0
            for j in range(i + 1):
                acc += A[i, j] * g[t, j]
            u[t, i] = acc
            if want_jac:
                for j in range(i + 1):
                    aij = A[i, j]
                    for m in range(na):
                        du[t, i, m] += aij * dg[t, j, m]
                    du[t, i, idx[i, j]] += g[t, j]
        acc = 0.0
        for i in range(s):
            acc += b[i] * g[t, i]
        r[t] = gam[t] * acc - 1.0
        if want_jac:
            for i in range(s):
                J[t, na + i] = gam[t] * g[t, i]
                for m in range(na):
                    J[t, m] += gam[t] * b[i] * dg[t, i, m]
    return r, J


def check_jacobian(s, p, seed=0):
    ch, off, gam = tables(p)
    rng = np.random.default_rng(seed)
    n = s * (s + 1) // 2 + s
    x = rng.normal(size=n) * 0.5
    r, J = eval_rj(x, s, ch, off, gam, True)
    h = 1e-6
    Jfd = np.zeros_like(J)
    for m in range(n):
        e = np.zeros(n); e[m] = h
        Jfd[:, m] = (eval_rj(x + e, s, ch, off, gam, False)[0] - eval_rj(x - e, s, ch, off, gam, False)[0]) / (2 * h)
    return np.max(np.abs(J - Jfd)) / np.max(np.abs(J))


def random_start(s, a11, rng):
    A = np.zeros((s, s))
    c = np.concatenate([[a11], rng.uniform(0, 1, s - 1)])
    for i in range(s):
        A[i, i] = rng.uniform(0, 0.4)
        for j in range(1, i):
            A[i, j] = rng.normal(0, 0.3)
        if i > 0:
            A[i, 0] = c[i] - A[i, 1:i + 1].sum()
    A[0, 0] = a11
    b = rng.uniform(0, 1, s)
    b /= b.sum()
    x = [A[i, j] for i in range(s) for j in range(i + 1)]
    return np.array(x + list(b))


def main():
    s, p, a11 = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
    nstart, seed, tlimit, outp = int(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6]), sys.argv[7]
    ch, off, gam = tables(p)
    n = s * (s + 1) // 2 + s
    rng = np.random.default_rng(seed)
    t0 = time.time()
    flog = open(outp + ".log", "x")
    fsol = open(outp + ".sol", "x")
    flog.write(f"# search_b.py s={s} p={p} a11={a11} nstart={nstart} seed={seed} tlimit={tlimit}\n")
    flog.write(f"# Jacobian vs central differences (rel. max error): {check_jacobian(s, p):.2e}\n")
    nsucc = 0
    best = (np.inf, None)
    done = 0
    for k in range(nstart):
        if time.time() - t0 > tlimit:
            break
        x0 = random_start(s, a11, rng)
        z0 = x0[1:]

        def fun(z):
            return eval_rj(np.concatenate([[a11], z]), s, ch, off, gam, False)[0]

        def jac(z):
            return eval_rj(np.concatenate([[a11], z]), s, ch, off, gam, True)[1][:, 1:]

        ts = time.time()
        try:
            sol = least_squares(fun, z0, jac=jac, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
            z = sol.x
        except Exception as ex:  # report, do not hide
            flog.write(f"start {k}: EXCEPTION {ex!r}\n"); flog.flush(); done += 1
            continue
        x = np.concatenate([[a11], z])
        rn = np.linalg.norm(fun(z))
        xm = np.max(np.abs(x))
        ok = rn < 1e-10 and xm < 1e3
        done += 1
        if ok:
            nsucc += 1
            fsol.write(f"# start {k} seed {seed} a11 {a11} res2 {rn:.3e}\n" + " ".join(f"{v:.17e}" for v in x) + "\n")
            fsol.flush()
        if rn < best[0]:
            best = (rn, x)
        flog.write(f"start {k}: res2 {rn:.3e} maxabs {xm:.3e} nfev {sol.nfev} time {time.time()-ts:.2f} {'SUCCESS' if ok else ''}\n")
        flog.flush()
    flog.write(f"SUMMARY s={s} p={p} a11={a11} seed={seed}: starts {done}, successes {nsucc}, "
               f"best res2 {best[0]:.3e}, time {time.time()-t0:.0f} s\n")
    if best[1] is not None:
        flog.write("BEST x: " + " ".join(f"{v:.17e}" for v in best[1]) + "\n")
    flog.close(); fsol.close()


if __name__ == "__main__":
    main()
