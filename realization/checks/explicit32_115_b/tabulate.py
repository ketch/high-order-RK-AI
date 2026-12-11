"""Collect the ODE logs into side-by-side tables: error and log2 ratio for each run (p400, p640, p400 rounded to 100 and 90 digits)."""
import sys, re
tag, pre = sys.argv[1], (sys.argv[2] if len(sys.argv) > 2 else 'ode')
runs = ['p400', 'p640', 'p400_r100', 'p400_r90']
data = {}
for r in runs:
    sec = None
    for l in open('%s_%s_%s.log' % (pre, tag, r)):
        m = re.match(r'problem (P\d), (local|global)', l)
        if m: sec = m.group(1) + ' ' + m.group(2); continue
        w = l.split()
        if sec and w and (w[0].startswith('2^-') or w[0].isdigit()):
            v = 'blowup' if 'blowup' in l else (w[1] + (' (%s)' % w[2] if len(w) > 2 else ''))
            data.setdefault(sec, {}).setdefault(w[0], {})[r] = v
for sec, rows in data.items():
    print('\n%s %s: error (log2 ratio)' % (tag, sec)); print('| h or N | ' + ' | '.join(runs) + ' |'); print('|---' * (len(runs) + 1) + '|')
    for k, d in rows.items():
        if all(d.get(r) == 'blowup' for r in runs): continue
        print('| %s | %s |' % (k, ' | '.join(d.get(r, '') for r in runs)))
