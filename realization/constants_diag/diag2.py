"""diag2.py DIR...: one-end counts of the warm-started beam (JSON results with keys k, stages, d, verify) against the pipeline.
N_dir(k): least stages over runs at k; N_pre(k): least d_k + k + 1 over runs at K >= k (prefixes; a system admissible at K is
admissible at every k <= K with dim E_k = d_k + k + 1, ../growth_measure/NOTES.md, Status [Q]); N_best = min of the two.
N_pipe(k), N1(k): pipe_counts.json.  Fits N = a k^(3/2) + b k + c on several ranges of k."""
import sys, json, glob, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
pipe = {int(k): v for k, v in json.load(open(os.path.join(HERE, 'pipe_counts.json')))['counts'].items()}
runs = []
for D in sys.argv[1:]:
    for fn in sorted(glob.glob(os.path.join(D, 'w*.json'))):
        r = json.load(open(fn))
        if 'd' not in r or 'k' not in r: continue
        if 'verify' in r and not (r['verify'][1] and r['verify'][2] and r['verify'][0] == r['stages']): print('NOT VERIFIED', fn); continue
        runs.append((fn, r['k'], r['stages'], r['d']))
Ndir, Npre, src = {}, {}, {}
for fn, K, n, d in runs:
    assert d[K] + K + 1 == n, fn
    if n < Ndir.get(K, 10**9): Ndir[K] = n; src[K] = os.path.basename(fn)
    for k in range(8, K + 1):
        v = d[k] + k + 1
        if v < Npre.get(k, 10**9): Npre[k] = v
ks = sorted(k for k in Npre if k >= 8)
Nb = {k: min(Ndir.get(k, 10**9), Npre[k]) for k in ks}
print('| k | N_dir (run at k) | N_pre (prefix) | N_best | N_pipe | N1 | N_pipe - N_best | incr. N_best | incr. N_pipe |')
print('|---|---|---|---|---|---|---|---|---|')
for k in ks:
    print('| %d | %s | %d | %d | %d | %d | %d | %s | %s |' % (k, Ndir.get(k, '-'), Npre[k], Nb[k], pipe[k][0], pipe[k][1], pipe[k][0] - Nb[k],
          Nb[k] - Nb[k - 1] if k - 1 in Nb else '-', pipe[k][0] - pipe[k - 1][0]))
def fit(K, Y):
    K = np.array(K, float); M = np.column_stack([K**1.5, K, np.ones_like(K)]); return np.linalg.lstsq(M, np.array(Y, float), rcond=None)[0]
kmax = max(ks)
for lo in (10, 14, 18, 22):
    for name, D in (('N_best', Nb), ('N_dir', Ndir)):
        K = [k for k in sorted(D) if lo <= k <= kmax]
        if len(K) < 4: continue
        a = fit(K, [D[k] for k in K]); ap = fit(K, [pipe[k][0] for k in K])
        print('fit k in [%d,%d] (%d values): %s: a = %.3f b = %.2f c = %.1f;  N_pipe on the same k: a = %.3f b = %.2f c = %.1f' % (lo, kmax, len(K), name, a[0], a[1], a[2], ap[0], ap[1], ap[2]))
K = list(range(20, 46)); ap = fit(K, [pipe[k][0] for k in K]); print('N_pipe fit k in [20,45]: a = %.3f (asymptotic 2 sqrt2/3 = %.3f)' % (ap[0], 2*2**0.5/3))
print('sources of N_dir:', src)
