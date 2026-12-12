"""misc_claims.py: secondary numerical statements of constants_diag/NOTES.md 1.3-1.4 from the results of own_bounds.py (results/B_*.json),
and the file results/S_lb_scenarios.txt (S_lb(p), p = 20..5000, for the scenarios stored (0) and thm11 (a), table g+h <= 80)."""
import json
import numpy as np
L = lambda s: json.load(open(f'results/B_{s}.json'))
A, B = L('stored'), L('stored12')
RA = {int(p): v for p, v in A['R'].items()}; RB = {int(p): v for p, v in B['R'].items()}
diff = [p for p in RA if RA[p] != RB[p]]
print('stored vs stored12: first differing order', min(diff), ' number of differing orders in 266..5000:', sum(1 for p in diff if 266 <= p <= 5000),
      ' any stored < stored12:', any(RA[p] < RB[p] for p in RA), ' gains at 300, 500, 1000:', [RA[p] - RB[p] for p in (300, 500, 1000)])
T1 = {int(p): v for p, v in L('thm1only')['R'].items()}
print('stored12 - thm1only at p = 1000, 2000, 5000:', [RB[p] - T1[p] for p in (1000, 2000, 5000)])
for s in ('thm1only', 'stored12', 'stored', 'capkF'):
    path = L(s)['path5']   # path5[i] = g_(5+i), least path to d_2500
    print(s, 'pairs (g_k, g_(k+1)) on the least path to d_2500 at k = 1000, 1001, 2400, 2401:', [(path[k - 5], path[k - 4]) for k in (1000, 1001, 2400, 2401)])
H1 = {int(p): v for p, v in L('H1')['R'].items()}; C = {int(p): v for p, v in L('capk')['R'].items()}; TH = {int(p): v for p, v in L('thm11')['R'].items()}
print('p = 100: stored', RA[100], 'thm11', TH[100], 'H1', H1[100], 'capk', C[100])
for s in ('stored', 'thm11', 'blkhalf'):
    D5 = {int(k): v for k, v in L(s)['D5'].items()}
    K = np.arange(500, 2501, dtype=float); Y = np.array([D5[int(k)] for k in K], float)
    c = np.linalg.lstsq(np.column_stack([K**1.5, K, np.ones_like(K)]), Y, rcond=None)[0]
    print(s, 'fit d_K = al K^1.5 + be K + ga on [500, 2500]: al = %.4f, al/sqrt2 = %.4f' % (c[0], c[0]/2**0.5))
with open('results/S_lb_scenarios.txt', 'w') as f:
    f.write('# check B of constants_diag: S_lb(p) from own_count.cpp + own_bounds.py, table g+h <= 80 (equal to the bound with any larger table\n'
            '# at these p, see CHECK.md 2).  Conditional on the rules of growth13/NOTES.md Section 2 holding for every pair (g,h).\n'
            '# columns: p  stored12 (as coded in bounds13.py)  stored (0)  thm11 (a)\n')
    for p in sorted(RA): f.write('%d %d %d %d\n' % (p, RB[p], RA[p], TH[p]))
