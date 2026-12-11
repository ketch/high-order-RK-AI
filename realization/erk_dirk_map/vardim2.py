"""Local dimensions of the solution set of the caterpillar conditions, by random linear slices [N].

For k = 0, 1, ..., add k random affine equations (complex) to the system of vardim.System and run Gauss-Newton with
backtracking from random complex starts. At each solution x of the sliced system, the local dimension of the unsliced
solution set at x is n - rank J_F(x) (J_F: Jacobian of the conditions alone). The answer is the set of values found;
a component of dimension d is found with probability > 0 when k = d.

Usage: python3 vardim2.py KIND P S NSTARTS KMAX [endO]
"""
import sys

import numpy as np

import vardim as V


def run(kind, p, s, N, kmax, endO=False, seed=1, verbose=True):
    S = V.System(kind, p, s, endO)
    rng = np.random.default_rng(seed)
    found = {}
    for k in range(kmax + 1):
        L = rng.standard_normal((k, S.n)) + 1j * rng.standard_normal((k, S.n))
        l0 = rng.standard_normal(k) + 1j * rng.standard_normal(k)
        G = lambda x: np.concatenate([S.F(x), L @ x - l0])

        def JG(x):
            return np.concatenate([S.Jac(x), L], axis=0)
        ok = 0
        for _ in range(N):
            x = (rng.standard_normal(S.n) + 1j * rng.standard_normal(S.n)) * 0.5
            g = G(x)
            ng = np.linalg.norm(g)
            for _ in range(300):
                if ng < 1e-12:
                    break
                dx = np.linalg.lstsq(JG(x), -g, rcond=None)[0]
                lam = 1.0
                while lam > 1e-4:
                    y = x + lam * dx
                    h = G(y)
                    if np.linalg.norm(h) < ng:
                        break
                    lam /= 2
                x, g, ng = y, h, np.linalg.norm(h)
                if np.linalg.norm(x) > 1e5:
                    break
            if ng > 1e-10:
                continue
            ok += 1
            sv = np.linalg.svd(S.Jac(x), compute_uv=False)
            rank = int(np.sum(sv > 1e-7 * sv[0]))
            d = S.n - rank
            found.setdefault(d, []).append(k)
        if verbose:
            print(f"  k={k}: {ok}/{N} solutions", flush=True)
    dims = {d: sorted(set(ks)) for d, ks in found.items()}
    print(f"{kind} p={p} s={s} endO={endO}: unknowns {S.n}, equations {len(S.W) + endO}; "
          f"local dimension: slice counts at which it was found {dims}", flush=True)
    return dims


if __name__ == "__main__":
    a = sys.argv
    run(a[1], int(a[2]), int(a[3]), int(a[4]), int(a[5]), len(a) > 6 and a[6] == "endO")
