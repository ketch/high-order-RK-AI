"""Chain methods (NOTES, Section 2): stages 2..s have prescribed orders q_2 <= ... <= q_s; stage i is a positive quadrature
formula on [0, c_i] of degree q_i - 1 that uses only earlier stages of order >= q_i - 1 (and stage 1); the output is
such a formula on [0,1] of degree p-1 on stages of order >= p-1. Search for given counts n_q (number of stages of order q).
Unknowns: squares of the entries of A and b. usage: python3 chain.py p n_1,...,n_{p-1} seconds seed out.jsonl
"""
import sys, json, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from numba import njit
from search_layers import lm
@njit
def system(x, cols, start, q, s):
    """rows 1..s-1 and the output (row s, node 1). Residuals (k+1) sum a c^k / c_i^(k+1) - 1, k = 1..q-1 (k = 0 holds by c = A1;
    for the output k = 0..p-1)"""
    n = len(x); c = np.zeros(s + 1); dc = np.zeros((s + 1, n)); ne = 0
    for i in range(1, s): ne += q[i] - 1
    ne += q[s]; r = np.zeros(ne); J = np.zeros((ne, n)); e = 0
    for i in range(1, s + 1):
        lo, hi = start[i], start[i + 1]
        if i < s:
            for t in range(lo, hi): c[i] += x[t]; dc[i, t] = 1.0
        else: c[i] = 1.0
        for k in range(0 if i == s else 1, q[i]):
            S = 0.0; f = (k + 1) / c[i] ** (k + 1)
            for t in range(lo, hi):
                j = cols[t]; pk = c[j] ** k if k > 0 else 1.0; S += x[t] * pk; J[e, t] += f * pk
                if k > 0 and j > 0:
                    g = f * x[t] * k * (c[j] ** (k - 1) if k > 1 else 1.0)
                    for m in range(start[j + 1]): J[e, m] += g * dc[j, m]
            r[e] = f * S - 1.0
            if i < s:
                for t in range(lo, hi): J[e, t] -= (k + 1) * f * S / c[i]
            e += 1
    return r, J
class Chain:
    def __init__(S, counts):
        S.p = len(counts) + 1; S.q = np.array([99] + [k + 1 for k, n in enumerate(counts) for _ in range(n)] + [S.p], dtype=np.int64)
        S.s = len(S.q) - 1; cols = []; start = [0, 0]
        for i in range(1, S.s + 1):
            cols += [j for j in range(i) if S.q[j] >= S.q[i] - 1]; start.append(len(cols))
        S.cols = np.array(cols); S.start = np.array(start)
    def F(S, z):
        r, J = system(z * z, S.cols, S.start, S.q, S.s); return r, J * (2 * z)
    def run(S, rng, maxit=300):
        c = np.zeros(S.s + 1); v = np.sort(rng.uniform(0, 1, S.s - 1) ** rng.uniform(1, 3)); c[1:S.s] = v; c[S.s] = 1
        x = np.zeros(len(S.cols))
        for i in range(1, S.s + 1):
            w = rng.exponential(size=S.start[i+1] - S.start[i]); x[S.start[i]:S.start[i+1]] = w * c[i] / w.sum()
        z, r = lm(S.F, np.sqrt(x), maxit); return np.abs(r).max(), z * z
    def AB(S, x):
        M = np.zeros((S.s + 1, S.s))
        for i in range(1, S.s + 1):
            for t in range(S.start[i], S.start[i+1]): M[i, S.cols[t]] = x[t]
        return M[:S.s], M[S.s]
if __name__ == "__main__":
    counts = [int(v) for v in sys.argv[1].split(',')]; T = float(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3]))
    S = Chain(counts); t0 = time.time(); n = 0; R = []; best = None
    while time.time() - t0 < T:
        r, x = S.run(rng); R.append(r)
        if best is None or r < best[0]: best = (r, x)
    R = np.array(R); print(counts, 's', S.s, 'p', S.p, 'starts', len(R), 'successes', (R < 1e-11).sum(), 'best', R.min())
    if best[0] < 1e-11 and len(sys.argv) > 4:
        open(sys.argv[4], 'a').write(json.dumps(dict(s=S.s, p=S.p, counts=counts, r=best[0], A=S.AB(best[1])[0].tolist(), b=S.AB(best[1])[1].tolist())) + '\n')
