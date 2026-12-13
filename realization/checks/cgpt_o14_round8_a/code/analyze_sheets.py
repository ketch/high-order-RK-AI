"""Group the sheets of sheets.py output by limit point and scale behaviour; sum the local exponents [N].

usage: python3 analyze_sheets.py OUT.json [OUT2.json ...]

On a branch of ramification e the e sheets are permuted by eps^(1/e) -> zeta eps^(1/e); summing the local
exponent eps d log|q|/d eps over them cancels every Puiseux correction not divisible by e, so a group sum equals
sum over its branches of v(q) up to O(eps), while single sheets carry errors O(eps^(1/e)).
Groups: limit of X (nearest point of the exact special fibre, or X -> infinity / X/k), and the sign of e_c
(c -> 0, c -> infinity, c finite nonzero).  Within a group, sheets are further split by the limit of X/k or
X (k - k*)^2 when X -> 0 or infinity, rounded to 3 digits.
"""
import json, sys
from collections import defaultdict

TOL = 0.04

# multiple points of the exact special fibres (fibre_sqf.py): X value -> multiplicity
import math
CLUSTERS = {'2': {0: 38, 4: 19}, '1': {0: 54, 1: 100}, '0': {0: 174, 1.25: 132}, 'inf': {1: 6},
            'q+': {complex(15, 15 ** 0.5) / 12: 98}, 'q-': {complex(15, -15 ** 0.5) / 12: 98}}
CUBIC0 = [complex(r) for r in __import__('numpy').roots([36, -73, -62, 99])]   # multiplicity 6 each at k = 0

def label(fib, X, Xk, eps):
    if abs(X) > 1e4:
        return 'X->inf'
    pts = dict(CLUSTERS[fib])
    if fib == '0':
        for r in CUBIC0:
            pts[r] = 6
    best = min(pts, key=lambda p: abs(X - p))
    if abs(X - best) < 0.05 * (1 + abs(best)):
        return 'X->%.4g%+.4gi (mult %d)' % (complex(best).real, complex(best).imag, pts[best])
    return 'simple point'

for path in sys.argv[1:]:
    d = json.load(open(path))
    fib = d['fibre']
    import cmath
    eps = 2.0 ** (-d['eps_exp']) * cmath.exp(0.37j)
    groups = defaultdict(list)
    for s in d['sheets']:
        ex = s['ex']
        X = complex(*s['X']); Xk = complex(*s['Xk'])
        cl = 'c->0' if ex['c'] > TOL else ('c->inf' if ex['c'] < -TOL else 'c finite')
        groups[(label(fib, X, Xk, eps), cl)].append(s)
    print('== fibre %s, eps = 2^-%d exp(0.37i), dps %d, step 2^-%d: %d sheets; worst selection residual 1e%.0f, '
          'worst row residual 1e%.0f, worst membership 1e%.0f'
          % (fib, d['eps_exp'], d['dps'], d['step'], len(d['sheets']), max(s['selres'] for s in d['sheets']),
             max(s['rowres'] for s in d['sheets']), max(s['memb'] for s in d['sheets'])))
    tot_boundary = 0.0
    tot_finite_pos = 0.0
    for key in sorted(groups):
        g = groups[key]
        sums = {q: sum(s['ex'][q] for s in g) for q in ('D', 'T', 'c', 'tau')}
        margin = min(s['selsep'] - s['selres'] for s in g)
        if key[1] != 'c finite' or abs(sums['tau']) > TOL:
            hist = defaultdict(int)
            for s_ in g:
                hist[tuple(round(s_['ex'][q], 1) for q in ('D', 'T', 'c', 'tau'))] += 1
            print('    per-sheet (e_D, e_T, e_c, e_tau) to 0.1: ' + ', '.join('%s x%d' % (k_, v) for k_, v in sorted(hist.items())))
            print('  %-40s %-9s sheets %3d  sums: D %8.3f  T %8.3f  c %8.3f  tau %8.4f   (D/c selection margin 10^%.0f)'
                  % (key[0], key[1], len(g), sums['D'], sums['T'], sums['c'], sums['tau'], margin))
        if key[1] != 'c finite':
            tot_boundary += sums['tau']
        elif sums['tau'] > TOL:
            tot_finite_pos += sums['tau']
    nfin = sum(len(g) for k, g in groups.items() if k[1] == 'c finite')
    print('  sum of e_tau over sheets with c -> 0 or infinity: %.4f' % tot_boundary)
    print('  sheets with c finite nonzero: %d; groups among them with positive e_tau sum: %.4f' % (nfin, tot_finite_pos))
