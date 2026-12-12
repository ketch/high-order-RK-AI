"""fits2_own.py: least-squares fits N = a k^(3/2) + b k + c of the Diagnostic 2 counts (from logs/table2_own.log) on the ranges of
constants_diag/NOTES.md 2.2.  N_dir is fitted on the k where a run at k exists (before the k = 38, 40 runs: k <= 36)."""
import numpy as np, json
rows = [l.split() for l in open('logs/table2_own.log') if l[0].isdigit()]
Nd = {int(r[0]): int(r[1]) for r in rows if r[1] != '-'}; Nb = {int(r[0]): int(r[3]) for r in rows}; Np = {int(r[0]): int(r[4]) for r in rows}
def fit(D, lo, hi):
    K = np.array([k for k in sorted(D) if lo <= k <= hi], float); Y = np.array([D[int(k)] for k in K], float)
    return np.linalg.lstsq(np.column_stack([K**1.5, K, np.ones_like(K)]), Y, rcond=None)[0][0]
for lo, hi in ((10, 40), (14, 40), (18, 40), (22, 40), (10, 36), (22, 36)):
    print('[%d,%d]  a(N_best) = %.2f  a(N_dir) = %.2f  a(N_pipe, all k) = %.2f  a(N_pipe, k of N_dir) = %.2f' % (lo, hi, fit(Nb, lo, hi), fit(Nd, lo, hi), fit(Np, lo, hi), fit({k: Np[k] for k in Nd}, lo, hi)))
