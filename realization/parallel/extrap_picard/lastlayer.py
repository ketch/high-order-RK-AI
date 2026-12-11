"""Odd-step midpoint skeleton of order p-1 (depth p-1) plus one final layer of K stages with free rows
(each depends on any base stage), all weights b free: search for classical (or linear) order p at depth p.
Usage: python3 lastlayer.py p K STARTS SEED [lin] [BASE]
  p even; base = odd skeleton with n = 3, 5, ..., p-1 (order p-1, depth p-1); BASE='gbs' uses instead GBS chains
  n = 2, 4, ..., p-2 (order p-2); BASE='trunc' = GBS(2,...,p) without its last stage (positive control: K = 1
  can restore GBS).
Variable projection: for given free rows alpha (K x s0), b = least-squares solution; residual gamma(t) Phi(t).b - 1.
scipy least_squares (LM, finite-difference Jacobian). Float64; a success here is only [N] evidence."""
import sys, numpy as np, skel
from fractions import Fraction as Fr
from scipy.optimize import least_squares

p = int(sys.argv[1]); K = int(sys.argv[2]); starts = int(sys.argv[3]); seed = int(sys.argv[4])
lin = 'lin' in sys.argv[5:]
base = 'trunc' if 'trunc' in sys.argv[5:] else ('gbs' if 'gbs' in sys.argv[5:] else 'odd')
if base == 'odd':
    chains = [('mid', Fr(1, n), n - 1) for n in range(3, p, 2)]
elif base == 'gbs':
    chains = [('mid', Fr(1, n), n - 1) for n in range(2, p - 1, 2)]
else:  # positive control: GBS(2,...,p) without the last stage of the n = p chain
    chains = [('mid', Fr(1, n), n - 1) for n in range(2, p - 1, 2)] + [('mid', Fr(1, p), p - 2)]
A0, _ = skel.build_A(chains)
s0 = len(A0)
A0f = np.array([[float(x) for x in r] for r in A0])
T = skel.trees_upto(p, caterpillar=lin)
gam = np.array([t[2] for t in T], dtype=float)
s = s0 + K


def phi(Af):
    n = len(T)
    Phi = np.ones((n, s)); APhi = np.zeros((n, s))
    for i, (o, ch, g) in enumerate(T):
        v = np.ones(s)
        for c in ch:
            v = v * APhi[c]
        Phi[i] = v; APhi[i] = Af @ v
    return Phi


def build(x):
    Af = np.zeros((s, s)); Af[:s0, :s0] = A0f
    Af[s0:, :s0] = x.reshape(K, s0)
    return Af


def res(x):
    Phi = phi(build(x)) * gam[:, None]
    b, *_ = np.linalg.lstsq(Phi, np.ones(len(T)), rcond=None)
    return Phi @ b - 1.0


rng = np.random.default_rng(seed)
best = None
print(f'p={p} {"linear" if lin else "classical"} base {base} ({s0} stages, depth {max(skel.levels(A0)) + 1}) + K={K} '
      f'free stages: {s} stages, {K * s0} free entries + {s} weights, {len(T)} conditions', flush=True)
for k in range(starts):
    x0 = rng.normal(0, 0.3, K * s0) / s0 + (1.0 / s0)
    sol = least_squares(res, x0, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
    r = np.max(np.abs(sol.fun))
    print(f'start {k}: max residual {r:.2e} nfev {sol.nfev}', flush=True)
    if best is None or r < best[0]:
        best = (r, sol.x)
print('best', best[0])
np.save(f'logs/lastlayer_p{p}_K{K}_{base}_{"lin" if lin else "cl"}_s{seed}.npy', best[1])
