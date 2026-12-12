"""Checker A: best residual and counts by closest node pair, per run group, from eo7.jl logs (own parser).
Usage: python3 pairs_by_res.py RUNDIR"""
import sys, os, glob
rd = sys.argv[1]
groups = {'(7,7) real d1 delta 1e-3 (A1-A4, D1, M1, M5, M6, G1, G2)': ['A1', 'A2', 'A3', 'A4', 'D1', 'M1', 'M5', 'M6', 'G1', 'G2'],
          '(7,7) real full delta 1e-3 (C1, M2, G3)': ['C1', 'M2', 'G3'],
          '(7,7) real d1 delta 1e-2 (B1, M3)': ['B1', 'M3'], '(7,7) real d1 delta 3e-3 R 300 (E1)': ['E1'],
          '(7,7) real d1 no barrier (M4)': ['M4'],
          '(7,7) complex (X1, X2, X3)': ['X1_%d' % i for i in range(1, 9)] + ['X2_6', 'X2_7', 'X3_1', 'X3_2']}
for g, names in groups.items():
    st = {}
    for n in names:
        for l in open(os.path.join(rd, n + '.log')):
            if not l.startswith('start '):
                continue
            w = l.split(); d = {w[i]: w[i + 1] for i in range(2, len(w) - 1, 2)}
            p = d.get('pair', '?'); r = float(d['res'])
            e = st.setdefault(p, [0, 0, float('inf'), None])
            e[0] += 1; e[1] += r < 1e-6
            if r < e[2]:
                e[2] = r; e[3] = (n, d['gap'], d['maxAb'])
    print('##', g)
    for p, e in sorted(st.items(), key=lambda x: x[1][2]):
        if e[1] or e[2] < 1e-5:
            print('  pair %-3s end points %6d  res<1e-6 %5d  best res %.2e (run %s, gap %s, max|A,b| %s)' % (p, e[0], e[1], e[2], *e[3]))
