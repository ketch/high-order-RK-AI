#!/usr/bin/env python3
"""Check B: own numerical test of the 'free final layer' claim [N].
Base: an exact skeleton of depth p-1 ('odd' = odd-step GBS of order p-1, or 'trunc' = GBS(2,...,p) with the last
stage of the longest chain removed, a positive control). Add K stages whose rows are free over all base stages
(so they can run together at step p-1, depth p); b free on all stages. Minimize the order-p residuals
gamma(t) b.Phi(t) - 1 over all trees of order <= p (variable projection: b by linear least squares).
Usage: python3 lastlayer_b.py p K base NSTARTS SEED
"""
import sys
import time
import numpy as np
from fractions import Fraction as F
from scipy.optimize import least_squares
import build_check as bc
import table_check as tc


def base_tableau(p, base):
    if base == 'odd':
        assert p % 2 == 0
        s, A, b, chains, ns, w = bc.build(p - 1)
        return s, A
    if base == 'trunc':
        assert p % 2 == 0
        s, A, b, chains = tc.build_steps(list(range(2, p + 1, 2)))
        last = chains[-1][-1]
        assert last == s
        A = {k: v for k, v in A.items() if k[0] != last}
        return s - 1, A
    raise ValueError(base)


import os
MAXNFEV = int(os.environ.get('MAXNFEV', '300'))


def main():
    p, K, base, nstarts, seed = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
    s0, A = base_tableau(p, base)
    lev, deps = bc.levels(s0, A)
    print(f'base {base}: {s0} stages, depth {1 + max(lev.values())}; adding K = {K} free stages; order {p}', flush=True)
    order, children, gamma, start = bc.gen_trees(p)
    nt = len(order)
    Af = np.zeros((s0, s0))
    for (i, j), v in A.items():
        Af[i - 1, j - 1] = float(v)
    Phi = np.zeros((nt, s0))
    APhi = np.zeros((nt, s0))
    for t in range(nt):
        v = np.ones(s0)
        for c in children[t]:
            v = v * APhi[c]
        Phi[t] = v
        APhi[t] = Af @ v
    gam = np.array(gamma, dtype=float)

    def full_phi(R):
        V = Phi @ R.T          # V[c, i] = sum_j R_ij Phi_old(c)_j  (A Phi of child c at new stage i)
        PN = np.ones((nt, K))
        for t in range(nt):
            for c in children[t]:
                PN[t] *= V[c]
        return np.hstack([Phi, PN])

    def resid(x):
        R = x.reshape(K, s0)
        M = full_phi(R) * gam[:, None]
        bsol, *_ = np.linalg.lstsq(M, np.ones(nt), rcond=None)
        return M @ bsol - 1.0

    if base == 'trunc' and K == 1:
        # sanity of the residual function: the deleted stage's own row (restores GBS) must give residual 0
        sF, AF, bF, chF = tc.build_steps(list(range(2, p + 1, 2)))
        x = np.array([float(AF.get((sF, j), 0)) for j in range(1, s0 + 1)])
        print(f'  exact row of the deleted stage: max residual {np.max(np.abs(resid(x))):.3e}', flush=True)
    rng = np.random.default_rng(seed)
    best = []
    t0 = time.time()
    for k in range(nstarts):
        x0 = rng.normal(size=K * s0) * rng.choice([0.05, 0.1, 0.3])
        sol = least_squares(resid, x0, method='lm', max_nfev=MAXNFEV * (K * s0 + 1), xtol=1e-15, ftol=1e-15, gtol=1e-15)
        r = np.max(np.abs(resid(sol.x)))
        best.append(r)
        print(f'  start {k}: max |gamma b.Phi - 1| = {r:.3e} ({time.time() - t0:.0f} s)', flush=True)
    print(f'RESULT p={p} K={K} base={base}: min over {nstarts} starts = {min(best):.3e}; sorted: '
          + ' '.join(f'{v:.3g}' for v in sorted(best)))


if __name__ == '__main__':
    main()
