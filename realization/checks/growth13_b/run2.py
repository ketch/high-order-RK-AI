"""run2.py: tables of N(g,h) (base model and all six rules), sensitivity to each rule, worst sequences, legality of the NOTES' sequences."""
import sys, time
from count_b import make, ALL
t0 = time.time()
base, new = make(), make(ALL)
pairs = [(g, h) for s in range(4, 13) for g in range(2, s - 1) for h in [s - g]]
TB, TN = {}, {}
for gh in pairs:
    TB[gh] = base(*gh); TN[gh] = new(*gh)
print('N(g,h), g+h <= 12: base model (count_own.better) / all six rules')
for g in range(2, 11):
    print(' g = %2d:' % g, '  '.join('h=%d: %d/%d' % (h, TB[(g, h)], TN[(g, h)]) for h in range(2, 13 - g)))
print('time %.1f s' % (time.time() - t0))
P = [(2,2),(2,3),(2,4),(2,5),(3,2),(3,3),(3,4),(4,2),(4,3),(5,2)]
print('\nsensitivity: all rules except one (pairs', P, ')')
print(' %-6s' % 'none', [TN[p] for p in P])
for r in sorted(ALL):
    f = make(ALL - {r}); print(' -%-5s' % r, [f(*p) for p in P])
print(' only one rule:')
for r in sorted(ALL):
    f = make({r}); print(' +%-5s' % r, [f(*p) for p in P])
f = make(ALL, l4='strong'); print(' all, L4 strong', [f(*p) for p in P])
f = make(ALL, complete=True); print(' all, complete sequences only', [f(*p) for p in P])
f = make(ALL, l3=3); print(' all, L3 with 3 (the bound of the notes of S2, before CS2)', [f(*p) for p in P])
print('\nworst sequences (one of possibly several):')
for p in P: print(' ', p, *new(*p, want_path=True))
print('time %.1f s' % (time.time() - t0))
