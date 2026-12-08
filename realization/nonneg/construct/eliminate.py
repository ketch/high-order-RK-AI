"""Remove stages by continuation inside the reduced system: the column of a stage (its weights in later rows and in b) is
scaled to 0 in steps while the conditions are solved again with the other entries.
usage: python3 eliminate.py in.jsonl out.jsonl seconds seed [smax]"""
import sys, time, json, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from search_layers import Solver, lm, MAXIT
def idx(i, j): return (i - 1) * (i - 2) // 2 + j - 1      # 1-based a_ij
def drop(x, s, j):
    m = s * (s - 1) // 2; y = []
    for i in range(1, s + 1):
        for k in range(1, i):
            if i != j and k != j: y.append(x[idx(i, k)])
    return np.array(y + [x[m + i - 1] for i in range(1, s + 1) if i != j])
def attempt(S, x, j, rng, maxfail=3):
    """move the column of stage j to zero; returns the solution with zero column or None"""
    s = S.s; R = S.R; col = [idx(i, j) for i in range(j + 1, s + 1)] + [R.m + j - 1]; col = np.array([q for q in col if q in set(S.fr)])
    oth = np.array([q for q in S.fr if q not in set(col)]); t = 1.0; step = .3; x = x.copy(); c0 = x[col].copy(); fails = 0
    y = np.sqrt(x[oth]); small = y < 3e-3; y[small] = rng.uniform(3e-3, 3e-2, small.sum())
    while t > 0:
        tn = max(0., t - step); fx = np.zeros(R.n); fx[col] = c0 * tn
        def F(z):
            w = fx.copy(); w[oth] = z * z; r, J = R(w); return r.copy(), J[:, oth] * (2 * z)
        z, r = lm(F, y, max(1500, MAXIT // 10))
        if np.abs(r).max() < 1e-11:
            t = tn; y = np.where(np.abs(z) < 2e-3, rng.uniform(2e-3, 2e-2, len(z)), np.abs(z)); zs = z; step *= 1.5; fails = 0
        else:
            step /= 2.5; fails += 1
            if fails > maxfail or step < 2e-2: return None
    out = np.zeros(R.n); out[oth] = zs ** 2; return out
if __name__ == "__main__":
    T = float(sys.argv[3]); rng = np.random.default_rng(int(sys.argv[4])); smax = int(sys.argv[5]) if len(sys.argv) > 5 else 99
    pool = [json.loads(l) for l in open(sys.argv[1])]; pool = [d for d in pool if d['s'] <= smax]; t0 = time.time(); tried = 0; stat = {}
    while time.time() - t0 < T:
        smin = min(d['s'] for d in pool); lev = smin if rng.random() < .75 else smin + 1
        C = [d for d in pool if d['s'] == lev]
        if not C: continue
        d = C[rng.integers(len(C))]; s, p = d['s'], d['p']; L = list(d['L']); q = {int(k): v for k, v in d.get('q', {}).items()}
        if rng.random() < .4:      # relax: lower layers give more allowed entries in b and in later use, at the price of order conditions already satisfied or not
            k = rng.integers(0, s - 1)
            if L[k] < p - 4: L[k] += 1     # more entries allowed in row k+2, fewer uses; kept only if x is compatible
            S = Solver(s, p, L, q); x = np.array(d['x'])
            if np.abs(x[[q for q in range(S.R.n) if q not in set(S.fr)]]).max() > 1e-9 or np.abs(S.R(x)[0]).max() > 1e-9: L = list(d['L']); q = {int(k): v for k, v in d.get('q', {}).items()}
        S = Solver(s, p, L, q); x = np.array(d['x']); j = int(rng.integers(2, s)); tried += 1
        y = attempt(S, x, j, rng)
        if y is None: continue
        xn = drop(y, s, j); Ln = L[:j-2] + L[j-1:]; qn = {k - (k > j): v for k, v in q.items() if k != j}; Sn = Solver(s - 1, p, Ln, qn); r = np.abs(Sn.R(xn)[0]).max()
        assert r < 1e-9, r
        e = dict(s=s - 1, p=p, L=[int(v) for v in Ln], q=qn, r=float(r), x=list(map(float, xn))); pool.append(e); open(sys.argv[2], 'a').write(json.dumps(e) + '\n')
        stat[s - 1] = stat.get(s - 1, 0) + 1
        if stat[s - 1] == 1: print('s', s - 1, Ln, round(time.time() - t0), 'tried', tried, flush=True)
    print('tried', tried, 'found', stat)
