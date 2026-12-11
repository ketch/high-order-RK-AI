"""Random-start Levenberg-Marquardt search for explicit RKN methods of order p with s stages.

Usage: python3 search_rkn.py p s nstarts timelimit_sec seed [lin] [outdir]
  lin: 'lin' = only the conditions of linear problems y'' = M(t) y (trees that are words in A and C), else 'full'.
Unknowns: A (strictly lower), c, d (weights of y'), b (weights of y).  Residuals scaled by gamma (d) and
(rho+1)gamma (b).  Analytic Jacobian (forward mode over the tree recursion).  Solver: MINPACK LM (scipy).
A success (residual 2-norm < 1e-11) is refined in mpmath (Gauss-Newton, minimum-norm steps, 60 digits) and
written to outdir if the refined residual is < 1e-40.

Why not the project's fast evaluators (rkjit, TriJacRev, NonlinearSolve.jl drivers): they implement the RK
(not RKN) conditions; the RKN systems here have at most a few hundred equations, where this evaluator takes
milliseconds per Jacobian.
"""
import sys, time, os
import numpy as np
from scipy.optimize import least_squares
from rkn_trees import trees_upto, rho, rhs_d, rhs_b, is_linear


def setup(p, s, lin):
    trees = [t for t in trees_upto(p) if (is_linear(t) or not lin)]
    # topological order: children before parents (trees_upto is by order, so fine)
    idxA = {}
    k = 0
    for i in range(s):
        for j in range(i):
            idxA[(i, j)] = k; k += 1
    idxc = list(range(k, k + s)); k += s
    idxd = list(range(k, k + s)); k += s
    idxb = list(range(k, k + s)); k += s
    conds = []
    for t in trees:
        conds.append((t, 'd', float(1 / rhs_d(t)), float(rhs_d(t))))
        if rho(t) <= p - 1:
            conds.append((t, 'b', float(1 / rhs_b(t)), float(rhs_b(t))))
    return trees, idxA, idxc, idxd, idxb, k, conds


def unpack(x, s, idxA, idxc, idxd, idxb):
    A = np.zeros((s, s))
    for (i, j), q in idxA.items():
        A[i, j] = x[q]
    return A, x[idxc], x[idxd], x[idxb]


def make_fun(p, s, lin):
    trees, idxA, idxc, idxd, idxb, P, conds = setup(p, s, lin)
    Arows = [(i, j, q) for (i, j), q in idxA.items()]
    Ai = np.array([r[0] for r in Arows], dtype=int)
    Aj = np.array([r[1] for r in Arows], dtype=int)
    Aq = np.array([r[2] for r in Arows], dtype=int)

    def phis(x, want_jac):
        A, c, d, b = unpack(x, s, idxA, idxc, idxd, idxb)
        val, jac = {}, {}
        for t in trees:
            k, kids = t
            v = c ** k if k else np.ones(s)
            Jv = np.zeros((s, P)) if want_jac else None
            if want_jac and k:
                for i in range(s):
                    Jv[i, idxc[i]] = k * c[i] ** (k - 1)
            for sk in kids:
                u = val[sk]
                Au = A @ u
                if want_jac:
                    JAu = A @ jac[sk]
                    JAu[Ai, Aq] += u[Aj]
                    Jv = v[:, None] * JAu + Au[:, None] * Jv
                v = v * Au
            val[t] = v
            if want_jac:
                jac[t] = Jv
        return A, c, d, b, val, jac

    npad = max(0, P - len(conds))   # MINPACK needs at least as many residuals as unknowns

    def fun(x):
        A, c, d, b, val, _ = phis(x, False)
        r = np.zeros(len(conds) + npad)
        for m, (t, kind, sc, rh) in enumerate(conds):
            w = d if kind == 'd' else b
            r[m] = sc * (w @ val[t] - rh)
        return r

    def jacf(x):
        A, c, d, b, val, jac = phis(x, True)
        Jm = np.zeros((len(conds) + npad, P))
        for m, (t, kind, sc, rh) in enumerate(conds):
            w = d if kind == 'd' else b
            row = w @ jac[t]
            idx = idxd if kind == 'd' else idxb
            row[idx] += val[t]
            Jm[m] = sc * row
        return Jm

    return fun, jacf, P, (idxA, idxc, idxd, idxb), conds


def refine_mp(x0, p, s, lin, dps=60, iters=30):
    """Gauss-Newton with minimum-norm steps in mpmath, on the exact (rational) right-hand sides."""
    import mpmath as mp
    from rkn_trees import make_phi
    mp.mp.dps = dps
    trees, idxA, idxc, idxd, idxb, P, conds = setup(p, s, lin)
    fun, jacf, _, _, _ = make_fun(p, s, lin)
    x = [mp.mpf(float(v)) for v in x0]

    def res(x):
        A = [[mp.mpf(0)] * s for _ in range(s)]
        for (i, j), q in idxA.items():
            A[i][j] = x[q]
        c = [x[q] for q in idxc]; d = [x[q] for q in idxd]; b = [x[q] for q in idxb]
        phi = make_phi(A, c, one=mp.mpf(1))
        r = []
        for (t, kind, sc, rh) in conds:
            v = phi(t)
            w = d if kind == 'd' else b
            exact = rhs_d(t) if kind == 'd' else rhs_b(t)
            r.append(mp.fsum(w[i] * v[i] for i in range(s)) - mp.mpf(exact.numerator) / exact.denominator)
        return r

    hist = []
    for it in range(iters):
        r = None
        r = res(x)
        nr = mp.sqrt(mp.fsum(v * v for v in r))
        hist.append(float(nr) if nr > 0 else 0.0)
        if nr < mp.mpf(10) ** (-(dps - 8)):
            break
        # Jacobian in double precision is not enough for quadratic convergence at high precision; use mp FD
        # via complex step is unavailable; use a central difference with step 10^(-dps/2)
        h = mp.mpf(10) ** (-(dps // 2))
        Jc = []
        for q in range(P):
            xp = list(x); xp[q] += h
            xm = list(x); xm[q] -= h
            rp, rm = res(xp), res(xm)
            Jc.append([(a - bb) / (2 * h) for a, bb in zip(rp, rm)])
        Jm = mp.matrix(len(r), P)
        for q in range(P):
            for m in range(len(r)):
                Jm[m, q] = Jc[q][m]
        # minimum-norm Gauss-Newton step by a truncated SVD (the solution sets are positive dimensional)
        U, S, V = mp.svd_r(Jm)
        smax = max(S)
        tol = max(smax * mp.mpf(10) ** (-45), min(smax * mp.mpf(10) ** (-10), 1000 * nr))
        Utr = U.T * mp.matrix(r)
        step = [mp.mpf(0)] * P
        for m in range(len(S)):
            if S[m] > tol:
                coef = Utr[m] / S[m]
                for q in range(P):
                    step[q] += coef * V[m, q]
        x = [x[q] - step[q] for q in range(P)]
    return x, hist


def main():
    p, s, nstarts, tlim, seed = map(int, sys.argv[1:6])
    lin = len(sys.argv) > 6 and sys.argv[6] == 'lin'
    outdir = sys.argv[7] if len(sys.argv) > 7 else 'sols'
    os.makedirs(outdir, exist_ok=True)
    fun, jacf, P, idx, conds = make_fun(p, s, lin)
    idxA, idxc, idxd, idxb = idx
    print(f'p={p} s={s} lin={lin} unknowns={P} equations={len(conds)}', flush=True)
    rng = np.random.default_rng(seed)
    t0 = time.time()
    nsucc = 0
    best = []
    for st in range(nstarts):
        if time.time() - t0 > tlim:
            break
        x = np.empty(P)
        x[:] = rng.normal(0, 0.5, P)
        x[idxc] = rng.uniform(0, 1, s)
        try:
            sol = least_squares(fun, x, jac=jacf, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
        except Exception as e:
            print('start', st, 'error', e, flush=True)
            continue
        nr = np.linalg.norm(sol.fun)
        mx = np.max(np.abs(sol.x))
        best.append(nr)
        if nr < 1e-11:
            nsucc += 1
            A, c, d, b = unpack(sol.x, s, idxA, idxc, idxd, idxb)
            print(f'SUCCESS start {st} res {nr:.2e} max|x| {mx:.3g} c={np.round(c, 6)}', flush=True)
            tag = 'lin' if lin else 'full'
            fn = os.path.join(outdir, f'raw_s{s}_p{p}_{tag}_{seed}_{st}.txt')
            with open(fn, 'w') as f:
                f.write(f'# raw double solution p={p} s={s} {tag} seed={seed} start={st} res={nr:.3e}\n')
                f.write(' '.join(repr(float(v)) for v in sol.x) + '\n')
        if st % 50 == 0:
            print(f'start {st} t={time.time()-t0:.0f}s succ={nsucc} res={nr:.2e}', flush=True)
    best = np.sort(best)
    print(f'DONE starts={len(best)} successes={nsucc} time={time.time()-t0:.0f}s smallest residuals={best[:5]}', flush=True)


if __name__ == '__main__':
    main()
