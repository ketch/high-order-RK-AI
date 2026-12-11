# Checker B (2026-12-11): stage orders of the finish end (game orientation) through the row form, and an
# attempt to remove the stages that are useful at no level, by replaying the play with Lemma A (iii)
# of realization/growth_measure/NOTES.md.  Numerical [N].
#
# Row form: F_j = columns of E_j with polynomial 0; R_j(m) = rows supported on stages <= m that are 0 on
# F_j (dim = m - rank F_j[1..m]); h_m = largest j <= k with R_j(m) > R_j(m-1); d_j = #{m : h_m < j}.
# Stage m is useful at level j <= h_m if its functional restricted to P_j is not in the span of the
# functionals of the earlier stages of order >= j.
#
# Replay: keep the useful stages in order, with their nodes, orders (capped at k) and functionals; for each,
# solve for alpha (row of order H-1 on the earlier kept stages with functional nu o J) and sigma (row of
# order H-1, zero at the earlier kept stages with the same node, functional nu o (t - y)); then
# r_i = sigma_i / (c_i - y) (0 if c_i = y), A_s = alpha - sum_i r_i A_i, eta_s = nu(1) - sum_i r_i eta_i.
# The result is checked with the port of env.verify (game_verify_b.verify_num).
#
# Usage: python compress_b.py METHOD_FILE DPS TAU K
import sys
import os
import mpmath as mp
from mpmath import mpf

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from spans_b import load, matvec, norm
from game_verify_b import game_system, verify_num


def nrank(M, tau):
    if M.rows == 0 or M.cols == 0:
        return 0
    S = mp.svd_r(M, compute_uv=False)
    return sum(1 for i in range(len(S)) if S[i] > tau)


def lstsq(M, rhs):
    """min-norm least squares via SVD; returns x and the relative residual."""
    U, S, V = mp.svd_r(M, full_matrices=False, compute_uv=True)
    smax = max(S[i] for i in range(len(S))) if len(S) else mpf(0)
    x = mp.matrix(M.cols, 1)
    for i in range(len(S)):
        if S[i] > smax * mpf(10) ** (-40):
            coef = mp.fsum(U[l, i] * rhs[l] for l in range(M.rows)) / S[i]
            for j in range(M.cols):
                x[j] += coef * V[i, j]
    res = M * x - rhs
    nr = mp.sqrt(mp.fsum(res[i] ** 2 for i in range(res.rows)))
    nb = mp.sqrt(mp.fsum(rhs[i] ** 2 for i in range(rhs.rows)))
    return x, nr / max(nb, mpf(1))


def levels(Ap, cp, eta, k, tau):
    """orthonormal bases Q_j of E_j (as lists of columns) with polynomials (coefficients in s)."""
    n = len(eta)
    nv = norm(eta)
    Q = [[x / nv for x in eta]]
    Ph = [[mpf(1) / nv] + [mpf(0)] * k]
    out = [(list(Q), list(Ph))]
    for j in range(1, k + 1):
        cols, pols = [], []
        for q, pq in zip(Q, Ph):
            for op in (0, 1):
                if op == 0:
                    x = matvec(Ap, q); px = [mpf(0)] + [pq[i] / (i + 1) for i in range(k)]
                else:
                    x = [ci * qi for ci, qi in zip(cp, q)]; px = [mpf(0)] + pq[:k]
                s = norm(x)
                x = [xi / s for xi in x]; px = [pi / s for pi in px]
                for _ in range(2):
                    for qq, pqq in zip(Q, Ph):
                        h = mp.fdot(qq, x)
                        x = [xi - h * qi for xi, qi in zip(x, qq)]
                        px = [pi - h * pj for pi, pj in zip(px, pqq)]
                cols.append(x); pols.append(px)
        X = mp.matrix(n, len(cols))
        for jj, x in enumerate(cols):
            for i in range(n):
                X[i, jj] = x[i]
        U, S, V = mp.svd_r(X, full_matrices=False, compute_uv=True)
        for i in range(len(S)):
            if S[i] > tau:
                Q.append([U[l, i] for l in range(n)])
                Ph.append([mp.fsum(V[i, jj] * pols[jj][d] for jj in range(len(cols))) / S[i] for d in range(k + 1)])
        out.append((list(Q), list(Ph)))
    return out


def kernel_cols(Q, Ph, j, tau):
    """basis of F_j = {sum y_i q_i : sum y_i phi_i = 0} as an n x f matrix."""
    r = len(Q); n = len(Q[0])
    Phi = mp.matrix(r, j + 1)
    for i in range(r):
        for d in range(j + 1):
            Phi[i, d] = Ph[i][d]
    # left null space of Phi: SVD of Phi^T (j+1 x r), full V
    U, S, V = mp.svd_r(Phi.T, full_matrices=True, compute_uv=True)
    rk = sum(1 for i in range(len(S)) if S[i] > tau)
    assert rk == j + 1, (j, rk)
    F = mp.matrix(n, r - rk)
    for c_ in range(rk, r):
        for l in range(n):
            F[l, c_ - rk] = mp.fsum(V[c_, i] * Q[i][l] for i in range(r))
    return F


def main():
    fn, dps, tau, k = sys.argv[1], int(sys.argv[2]), mpf(sys.argv[3]), int(sys.argv[4])
    mp.mp.dps = dps
    tau = mpf(sys.argv[3])
    A, b, c = load(fn)
    Ap, cp, eta = game_system(A, b, c)
    n = len(eta)
    lev = levels(Ap, cp, eta, k, tau)
    Fs = [kernel_cols(lev[j][0], lev[j][1], j, tau) for j in range(k + 1)]
    print(f'# {fn}: finish end in game orientation, n = {n}, k = {k}; dim E_j:', [len(lev[j][0]) for j in range(k + 1)],
          ' dim F_j:', [Fs[j].cols for j in range(k + 1)])
    # stage orders
    def dimR(j, m):
        F = Fs[j]
        if F.cols == 0:
            return m
        sub = mp.matrix(m, F.cols)
        for i in range(m):
            for l in range(F.cols):
                sub[i, l] = F[i, l]
        return m - nrank(sub, tau)
    h = []
    for m in range(1, n + 1):
        hm = -1
        for j in range(k + 1):
            if dimR(j, m) > dimR(j, m - 1):
                hm = j
        h.append(hm)
    print('# orders h_m (capped at k):', h)
    print('# d_j = #{m: h_m < j}:', [sum(1 for x in h if x < j) for j in range(1, k + 1)])
    # rows and functionals (moments nu(s^d), d <= h_m)
    rows, funcs = [], []
    for m in range(1, n + 1):
        H = h[m - 1]
        F = Fs[H]
        if F.cols:
            M = mp.matrix(F.cols, m - 1) if m > 1 else None
            rhs = mp.matrix(F.cols, 1)
            for l in range(F.cols):
                rhs[l] = -F[m - 1, l]
                for i in range(m - 1):
                    M[l, i] = F[i, l]
            if m > 1:
                x, res = lstsq(M, rhs)
            else:
                x, res = mp.matrix(0, 1), norm([rhs[l] for l in range(F.cols)])
            assert res < mpf(10) ** -30, (m, res)
            r = [x[i] for i in range(m - 1)] + [mpf(1)] + [mpf(0)] * (n - m)
        else:
            r = [mpf(0)] * (m - 1) + [mpf(1)] + [mpf(0)] * (n - m)
        Q, Ph = lev[H]
        Mm = mp.matrix(len(Q), H + 1); rh = mp.matrix(len(Q), 1)
        for i in range(len(Q)):
            rh[i] = mp.fdot(r, Q[i])
            for d in range(H + 1):
                Mm[i, d] = Ph[i][d]
        mu, res = lstsq(Mm, rh)
        assert res < mpf(10) ** -30, ('functional', m, res)
        rows.append(r); funcs.append([mu[d] for d in range(H + 1)])
    # usefulness
    useful = []
    for m in range(n):
        lv = []
        for j in range(h[m] + 1):
            prev = [funcs[i][:j + 1] for i in range(m) if h[i] >= j]
            Mp = mp.matrix(len(prev) + 1, j + 1)
            for i, f in enumerate(prev + [funcs[m][:j + 1]]):
                nf = norm(f)
                for d in range(j + 1):
                    Mp[i, d] = f[d] / nf
            r1 = nrank(Mp, tau)
            if prev:
                M0 = mp.matrix(len(prev), j + 1)
                for i in range(len(prev)):
                    for d in range(j + 1):
                        M0[i, d] = Mp[i, d]
                r0 = nrank(M0, tau)
            else:
                r0 = 0
            if r1 > r0:
                lv.append(j)
        useful.append(lv)
    keep = [m for m in range(n) if useful[m]]
    print('# useful levels per stage:', [(m + 1, h[m], (min(u), max(u)) if u else None) for m, u in enumerate(useful)])
    print(f'# stages useful at some level: {len(keep)} of {n}; useless: {[m + 1 for m in range(n) if not useful[m]]}')
    # replay
    nodes = [cp[m] for m in keep]
    Hs = [h[m] for m in keep]
    nus = [funcs[m] for m in keep]
    N = len(keep)
    A2 = [[mpf(0)] * N for _ in range(N)]
    eta2 = [mpf(0)] * N
    R2 = []        # rows (length N)
    worst = mpf(0)

    def realize(target, deg, s, vanish):
        """row on stages < s of order >= deg with functional target (moments 0..deg), zero at the stages in vanish."""
        cand = [i for i in range(s) if Hs[i] >= deg]
        neq = (deg + 1) + len(vanish)
        M = mp.matrix(neq, max(len(cand), 1)); rhs = mp.matrix(neq, 1)
        for jj, i in enumerate(cand):
            for d in range(deg + 1):
                M[d, jj] = nus[i][d]
            for vv, st in enumerate(vanish):
                M[deg + 1 + vv, jj] = R2[i][st]
        for d in range(deg + 1):
            rhs[d] = target[d]
        x, res = lstsq(M, rhs)
        row = [mpf(0)] * N
        for jj, i in enumerate(cand):
            for l in range(N):
                row[l] += x[jj] * R2[i][l]
        return row, res

    for s in range(N):
        y, H, nu = nodes[s], Hs[s], nus[s]
        r = [mpf(0)] * N
        r[s] = mpf(1)
        if H >= 1:
            nuJ = [nu[d + 1] / (d + 1) for d in range(H)]                 # (nu o J)(s^d) = nu(s^(d+1))/(d+1), d <= H-1
            nuT = [nu[d + 1] - y * nu[d] for d in range(H)]               # (nu o (s - y))(s^d)
            same = [i for i in range(s) if abs(nodes[i] - y) < mpf(10) ** -30]
            alpha, r1 = realize(nuJ, H - 1, s, [])
            sigma, r2 = realize(nuT, H - 1, s, same)
            worst = max(worst, r1, r2)
            if r2 > mpf(10) ** -30 or r1 > mpf(10) ** -30:
                print(f'   stage {s + 1} (original {keep[s] + 1}, node {mp.nstr(y, 6)}, order {H}): residual alpha {mp.nstr(r1, 3)}, sigma {mp.nstr(r2, 3)}, same-node stages {[i + 1 for i in same]}')
            for i in range(s):
                if i not in same:
                    r[i] = sigma[i] / (nodes[i] - y)
            for l in range(N):
                A2[s][l] = alpha[l] - mp.fsum(r[i] * A2[i][l] for i in range(s))
        eta2[s] = nu[0] - mp.fsum(r[i] * eta2[i] for i in range(s))
        R2.append(r)
    # strict lower triangularity of A2: entries at l >= s are combinations of rows of earlier stages
    up = max((abs(A2[s][l]) for s in range(N) for l in range(s, N)), default=mpf(0))
    print(f'# replay: {N} stages, worst relative residual of the row solves {mp.nstr(worst, 3)}, max |A2| on or above the diagonal {mp.nstr(up, 3)}')
    for s in range(N):
        for l in range(s, N):
            A2[s][l] = mpf(0)
    for kk in range(1, k + 1):
        dimE, adm, aeta, log, cs, ps, rws = verify_num(A2, nodes, eta2, kk, mpf(10) ** -35)
        print(f'== reduced system, k = {kk}: dim E_k = {dimE}, admissible = {adm}, |A eta - C eta| = {mp.nstr(aeta, 3)}, '
              f'column rank kept {mp.nstr(cs[0], 3)} rejected {mp.nstr(cs[1], 3)}, d_k = {dimE - kk - 1}')


if __name__ == '__main__':
    main()
