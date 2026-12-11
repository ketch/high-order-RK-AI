"""Check A of realization/zhang_review: does F_6 of a 19-stage order-12 tableau contain a single-clock vector
outside F_5 + C F_5 (hypothesis of Zhang's erk12-nineteen-five-pure-localized-spill)?  Reuses the
reviewer's pure.py (run as a module) for the spaces F_j.  Usage: python3 singleclock.py FILE 19"""
import sys, runpy, mpmath as mp
here = __file__.rsplit('/', 1)[0]
g = runpy.run_path(here + '/../../zhang_review/erk_scripts/pure.py', run_name='pure')
S, c, F5, F6, orth, intersect, Cv = g['S'], g['c'], g['F'][5], g['F'][6], g['orth'], g['intersect'], g['Cv']
V = orth(F5 + [Cv(v) for v in F5])
# group stages by clock
groups = []
for i in range(S):
    for gr in groups:
        if abs(c[gr[0]] - c[i]) < mp.mpf(10)**-40: gr.append(i); break
    else: groups.append([i])
print('clock groups (stage numbers):', [[i+1 for i in gr] for gr in groups])
for gr in groups:
    coord = [[mp.mpf(1) if i == k else mp.mpf(0) for i in range(S)] for k in gr]
    W = intersect(F6, coord)              # single-clock part of F6
    WV = intersect(W, V) if W else []
    print(f'clock {mp.nstr(c[gr[0]], 6)} stages {[i+1 for i in gr]}: dim(F6 on it) = {len(W)}, of which in F5+CF5: {len(WV)}')
