"""Nonzero beta whose gamma_beta has the classical profile r(j,k) = min(j,k) + 1 (all j + k <= p - 1).

usage: python3 curve.py p eps nstarts seed
Equations: for every maximal block (j + k = p - 1), q = min(j, k), the Schur complement of the stability block
(rows A^i, columns A^m 1, i, m <= q; constant, nonsingular) vanishes; plus |beta|^2 = eps^2.
Stage 1: scipy least_squares (float).  Stage 2: Gauss-Newton in mpmath (dps 150) with central-difference
Jacobian.  Stage 3: certification by SVD of every Hankel block at dps 150, and the Jacobian of the Schur
equations (without the normalization) at the point.
"""
import sys, random
import numpy as np
import mpmath as mp
from scipy.optimize import least_squares
import cat


def coords_of(p):
    out = []
    for n in range(1, p - 1):
        out += [cat.word_tree(w) for w in cat.cat_words(n)]
    return out


def gamma_from(x, p, coords, one):
    trees = cat.caterpillars(p)
    beta = {t: one * 0 for t in trees}
    for t, v in zip(coords, x):
        beta[t] = v
    return cat.conjugate(beta, trees, one)


def stab_words(q):
    return ["A" * i for i in range(q + 1)]


def schur_eqs(g, p, inv):
    out = []
    gw = lambda w: g[cat.word_tree(w)]
    for j in range(p):
        k = p - 1 - j
        q = min(j, k)
        Sr, Sc = stab_words(q), stab_words(q)
        R = [u for u in cat.rows_words(j) if u not in Sr]
        X = [v for v in cat.cols_words(k) if v not in Sc]
        S = [[gw(u + v) for v in Sc] for u in Sr]
        Si = inv(S)
        for u in R:
            left = [gw(u + v) for v in Sc]
            lS = [sum(left[a] * Si[a][b] for a in range(q + 1)) for b in range(q + 1)]
            for v in X:
                out.append(gw(u + v) - sum(lS[b] * gw(Sc[b] + v) for b in range(q + 1)))
    return out


def inv_float(S):
    return np.linalg.inv(np.array(S, dtype=float)).tolist()


def inv_mp(S):
    Mi = mp.matrix(S) ** -1
    return [[Mi[i, j] for j in range(Mi.cols)] for i in range(Mi.rows)]


def F_float(x, p, coords, eps):
    g = gamma_from(list(x), p, coords, 1.0)
    return np.array(schur_eqs(g, p, inv_float) + [float(np.dot(x, x)) - eps ** 2])


def F_mp(x, p, coords, eps, norm=True):
    g = gamma_from(list(x), p, coords, mp.mpf(1))
    eqs = schur_eqs(g, p, inv_mp)
    if norm:
        eqs.append(mp.fsum(xi ** 2 for xi in x) - eps ** 2)
    return mp.matrix(eqs)


def jac_mp(x, p, coords, eps, norm=True, h=None):
    h = h or mp.mpf(10) ** (-mp.mp.dps // 3)
    cols = []
    for i in range(len(x)):
        xp = list(x); xm = list(x)
        xp[i] += h; xm[i] -= h
        cols.append((F_mp(xp, p, coords, eps, norm) - F_mp(xm, p, coords, eps, norm)) / (2 * h))
    J = mp.matrix(len(cols[0]), len(x))
    for i in range(len(x)):
        for r in range(len(cols[0])):
            J[r, i] = cols[i][r]
    return J


def refine(x, p, coords, eps, iters=12):
    for it in range(iters):
        Fv = F_mp(x, p, coords, eps)
        J = jac_mp(x, p, coords, eps)
        # Gauss-Newton step via normal equations (J has full column rank at an isolated point)
        dx = mp.lu_solve(J.T * J, -(J.T * Fv))
        x = [x[i] + dx[i] for i in range(len(x))]
        res = mp.norm(F_mp(x, p, coords, eps))
        print("   GN it %d: |F| = %s, |dx| = %s" % (it, mp.nstr(res, 3), mp.nstr(mp.norm(dx), 3)))
        if res < mp.mpf(10) ** (-mp.mp.dps + 15):
            break
    return x


def certify(x, p, coords):
    g = gamma_from(list(x), p, coords, mp.mpf(1))
    gw = lambda w: g[cat.word_tree(w)]
    worst_drop, worst_keep, prof = mp.mpf(0), mp.mpf(1), {}
    for j in range(p):
        for k in range(p - j):
            M = mp.matrix([[gw(u + v) for v in cat.cols_words(k)] for u in cat.rows_words(j)])
            if M.rows < M.cols:
                M = M.T
            sv = sorted([abs(s) for s in mp.svd_r(M, compute_uv=False)], reverse=True)
            q = min(j, k)
            keep, drop = sv[q] / sv[0], (sv[q + 1] / sv[0] if len(sv) > q + 1 else mp.mpf(0))
            worst_keep, worst_drop = min(worst_keep, keep), max(worst_drop, drop)
            prof[(j, k)] = sum(1 for s in sv if s > mp.mpf(10) ** -60 * sv[0])
    e = cat.exact_flow(cat.caterpillars(p), mp.mpf(1))
    dev = {n: max(abs(g[t] - e[t]) for t in cat.caterpillars(p) if cat.order(t) == n) for n in range(2, p + 1)}
    return prof, worst_keep, worst_drop, dev


def main():
    p, eps, ns, seed = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    dps = int(sys.argv[5]) if len(sys.argv) > 5 else 150
    coords = coords_of(p)
    n = len(coords)
    rng = np.random.default_rng(seed)
    for st in range(ns):
        x0 = rng.standard_normal(n); x0 *= eps / np.linalg.norm(x0)
        sol = least_squares(F_float, x0, args=(p, coords, eps), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
        r = np.linalg.norm(sol.fun)
        print("=== p=%d eps=%g start %d: float residual %.2e" % (p, eps, st, r))
        if r > 1e-8:
            print("   not converged; skipped")
            continue
        mp.mp.dps = dps
        x = refine([mp.mpf(float(v)) for v in sol.x], p, coords, mp.mpf(str(eps)))
        prof, keep, drop, dev = certify(x, p, coords)
        classical = all(prof[(j, k)] == min(j, k) + 1 for (j, k) in prof)
        print("   classical profile: %s; smallest kept sigma_(q+1)/sigma_1 = %s; largest sigma_(q+2)/sigma_1 = %s"
              % (classical, mp.nstr(keep, 3), mp.nstr(drop, 3)))
        print("   |beta| = %s; max|gamma - e| by order: %s" % (mp.nstr(mp.sqrt(mp.fsum(v ** 2 for v in x)), 5),
                                                           {k: mp.nstr(v, 3) for k, v in dev.items()}))
        print("   beta:", ", ".join("%s" % mp.nstr(v, 8) for v in x))
        J = jac_mp(x, p, coords, None, norm=False)
        sv = sorted([abs(s) for s in mp.svd_r(J, compute_uv=False)], reverse=True)
        print("   Jacobian of Schur equations (%d x %d) singular values: %s" % (J.rows, J.cols, [mp.nstr(s, 3) for s in sv]))
        sys.stdout.flush()


if __name__ == "__main__":
    main()
