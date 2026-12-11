"""Checker B's own search for explicit RK tableaux of linear order p with 2 stages per level (2 processors).

Formulation (independent of realization/parallel/p9): the full tableau, stage 0 alone on level 0, stages 2k-1, 2k on
level k = 1..L (depth L+1). Unknowns: a_ij for level(j) < level(i) (including j = 0) and all weights b_i.
Nodes c = A 1 are computed, not free. Conditions (linear order p): b W 1 = int_0^1 (W applied to 1) for the empty word
and every word W = W'C with |W'| <= p-2 (words ending in A give the same column as the word ending in C, since A1 = C1),
i.e. 2^(p-1) conditions. Residual r_W = (b W 1)/tau_W - 1; analytic Jacobian by forward propagation.
Solver: scipy least_squares, method 'lm' (MINPACK). Screen: float64 Gauss-Newton with a truncated-SVD
minimum-norm step (regular solutions drop to ~1e-14).

Usage: python3 search.py p L nstarts seed outdir
"""
import sys, os, time
from fractions import Fraction
import numpy as np
from scipy.optimize import least_squares


def setup(p, L):
    lev = [0] + [k for k in range(1, L + 1) for _ in range(2)]
    s = len(lev)
    apos = [(i, j) for i in range(s) for j in range(s) if lev[j] < lev[i]]
    # words: list of (parent, letter) with W = letter * parent; letter 'C' or 'A'; tau via monomials
    # W applied to 1 = kap * t^deg; tau = kap / (deg + 1)
    words = [(-1, 'e')]; kap = [Fraction(1)]; deg = [0]; length = [0]
    for l in range(1, p):
        for k in [k for k in range(len(words)) if length[k] == l - 1]:
            for x in 'CA':
                words.append((k, x)); length.append(l)
                kap.append(kap[k] if x == 'C' else kap[k] / (deg[k] + 1)); deg.append(deg[k] + 1)
    tau = [kap[k] / (deg[k] + 1) for k in range(len(words))]
    # keep the empty word and words whose last-applied letter (the one acting on 1) is C
    first = [None] * len(words)
    for k, (par, x) in enumerate(words):
        first[k] = x if par <= 0 else first[par]
    keep = [k for k in range(len(words)) if words[k][1] == 'e' or first[k] == 'C']
    assert len(keep) == 2 ** (p - 1)
    return dict(p=p, L=L, lev=lev, s=s, apos=apos, words=words, tau=np.array([float(t) for t in tau]),
                taufr=tau, keep=np.array(keep), na=len(apos))


def unpack(M, x):
    s = M['s']; A = np.zeros((s, s))
    for q, (i, j) in enumerate(M['apos']):
        A[i, j] = x[q]
    b = x[M['na']:]
    return A, b


def resjac(M, x, jac=True):
    s, na = M['s'], M['na']; A, b = unpack(M, x); c = A.sum(1)
    rows = np.array([i for i, j in M['apos']]); colsj = np.array([j for i, j in M['apos']])
    nw = len(M['words']); X = [None] * nw; dX = [None] * nw
    X[0] = np.ones(s); dX[0] = np.zeros((s, na)) if jac else None
    for k in range(1, nw):
        par, letter = M['words'][k]; Xu = X[par]
        if letter == 'C':
            X[k] = c * Xu
            if jac:
                d = c[:, None] * dX[par]; d[rows, np.arange(na)] += Xu[rows]; dX[k] = d
        else:
            X[k] = A @ Xu
            if jac:
                d = A @ dX[par]; d[rows, np.arange(na)] += Xu[colsj]; dX[k] = d
    keep = M['keep']; tau = M['tau'][keep]
    r = np.array([b @ X[k] for k in keep]) / tau - 1
    if not jac:
        return r
    J = np.zeros((len(keep), na + s))
    for m, k in enumerate(keep):
        J[m, :na] = b @ dX[k] / tau[m]; J[m, na:] = X[k] / tau[m]
    return r, J


def start(M, rng, kind):
    s, L, lev = M['s'], M['L'], M['lev']
    if kind == 'nodes':   # nodes spread over (0, 1] by level, rows spread evenly with noise
        c = np.zeros(s)
        for k in range(1, L + 1):
            lo, hi = (k - 1) / L, (k + 1) / L
            c[2 * k - 1:2 * k + 1] = np.sort(rng.uniform(max(lo, 0.02), min(hi, 1.0), 2))
        A = np.zeros((s, s))
        for i in range(1, s):
            pred = [j for j in range(s) if lev[j] < lev[i]]
            w = 1 + 0.3 * rng.standard_normal(len(pred)); A[i, pred] = c[i] * w / w.sum()
        b = np.abs(1 + 0.3 * rng.standard_normal(s)); b /= b.sum()
    else:                  # 'rand': entries N(0, 0.25^2), b near 1/s
        A = np.zeros((s, s))
        for i, j in M['apos']:
            A[i, j] = 0.25 * rng.standard_normal()
        b = (1 + 0.5 * rng.standard_normal(s)) / s
    return np.concatenate([[A[i, j] for i, j in M['apos']], b])


def screen(M, x, steps=6):
    hist = []
    for _ in range(steps):
        r, J = resjac(M, x)
        U, sv, Vt = np.linalg.svd(J, full_matrices=False)
        rk = int((sv > 1e-10 * sv[0]).sum())
        dx = Vt[:rk].T @ ((U[:, :rk].T @ r) / sv[:rk])
        xn = x - dx; rn = np.abs(resjac(M, xn, jac=False)).max()
        hist.append(rn)
        if rn < np.abs(r).max():
            x = xn
        else:
            break
    return x, hist, rk


def describe(M, x):
    A, b = unpack(M, x); c = A.sum(1); L = M['L']
    lv = [c[2 * k - 1:2 * k + 1] for k in range(1, L + 1)]
    gaps = [abs(q[0] - q[1]) for q in lv]
    return dict(minc1=float(np.abs(lv[0]).min()), mingap=float(min(gaps)), gaplev=int(np.argmin(gaps)) + 1,
                maxcoef=float(np.abs(x).max()), nodes=c)


def main():
    p, L, n, seed, outdir = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    os.makedirs(outdir, exist_ok=True)
    M = setup(p, L); rng = np.random.default_rng(seed)
    print(f"p={p} levels 1..{L} (depth {L + 1}), {M['s']} stages, {M['na'] + M['s']} unknowns, {len(M['keep'])} conditions",
          flush=True)
    for k in range(n):
        kind = 'nodes' if k % 2 == 0 else 'rand'
        x0 = start(M, rng, kind); t0 = time.time()
        f = lambda x: resjac(M, x, jac=False); jf = lambda x: resjac(M, x)[1]
        sol = least_squares(f, x0, jac=jf, method='lm', x_scale='jac', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
        nfev = sol.nfev
        # continuation for promising points: up to 4 more rounds of 4000 evaluations while the residual still drops
        for _ in range(4):
            r0 = float(np.abs(sol.fun).max())
            if not (1e-11 < r0 < 1e-4) or sol.status != 0:
                break
            sol = least_squares(f, sol.x, jac=jf, method='lm', x_scale='jac', xtol=1e-15, ftol=1e-15, gtol=1e-15,
                                max_nfev=4000)
            nfev += sol.nfev
            if float(np.abs(sol.fun).max()) > 0.5 * r0:
                break
        sol.nfev = nfev
        x = sol.x; res = float(np.abs(sol.fun).max()); d = describe(M, x)
        line = (f"k{k} {kind} LM res {res:.2e} nfev {sol.nfev} max|coef| {d['maxcoef']:.3g} "
                f"min|c|L1 {d['minc1']:.2e} min gap {d['mingap']:.2e} (L{d['gaplev']}) t {time.time() - t0:.0f}s")
        if res < 1e-8 and d['maxcoef'] < 1e4:
            xs, hist, rk = screen(M, x); d2 = describe(M, xs)
            line += (f" | screen {' '.join(f'{h:.1e}' for h in hist)} rank {rk} -> min|c|L1 {d2['minc1']:.2e} "
                     f"min gap {d2['mingap']:.2e} (L{d2['gaplev']}) max|coef| {d2['maxcoef']:.3g}")
            np.savetxt(os.path.join(outdir, f"p{p}_L{L}_s{seed}_k{k}.txt"), xs, fmt='%.17e')
        print(line, flush=True)


if __name__ == '__main__':
    main()
