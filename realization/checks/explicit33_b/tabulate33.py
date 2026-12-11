"""Summaries of the logs in logs/ (checker B, explicit33): forest and series tests (largest defect through order 33, values at
34 and 35) and the ODE exponents. Usage: python3 tabulate33.py LOGDIR"""
import sys, glob, os, re
D = sys.argv[1]
for T in ('A33t_1d', 'A33t_2d', 'A33u_1d'):
    f = os.path.join(D, 'forest_%s_s8191.log' % T)
    if os.path.exists(f) and ':' in open(f).read():
        v = [float(x) for x in open(f).read().split(':')[1].split()]
        print('forest %s seed 8191, 160 digits: orders 1-33 max %.1e (at order %d); order 34 %.1e; order 35 %.1e'
              % (T, max(v[:33]), 1 + v.index(max(v[:33])), v[33], v[34]))
    f = os.path.join(D, 'series_%s_131415.log' % T)
    if os.path.exists(f):
        for l in open(f):
            if l.startswith('system'):
                w = l.split(); s = w[1]; v = [float(x) for x in w[7:]]
                print('series %s system %s, 170 digits: orders 1-33 max %.1e; order 34 %.2g; order 35 %.2g' % (T, s, max(v[:33]), v[33], v[34]))
for f in sorted(glob.glob(os.path.join(D, 'ode_*.log'))):
    print('\n' + os.path.basename(f)); prob = None; kind = None; rows = []
    for l in open(f):
        m = re.match(r'problem (\w), (local|global)', l)
        if m:
            if rows: print('  %s %s: %s' % (prob, kind, '; '.join(rows)))
            prob, kind, rows = m.group(1), m.group(2), []; continue
        w = l.split()
        if prob and w and (w[0].startswith('2^') or w[0].isdigit()) and 'blowup' not in l:
            rows.append('%s %s%s' % (w[0], w[1], (' (%s)' % w[2][:5]) if len(w) > 2 else ''))
    if rows: print('  %s %s: %s' % (prob, kind, '; '.join(rows)))
