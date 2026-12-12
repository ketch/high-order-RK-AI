"""Per-log statistics of eo7.jl runs. Usage: python3 summarize.py runs/*.log
Columns: starts, candidates (res < 1e-10), CPU seconds, seconds per start, starts ending at the gap barrier
(gap < 1.05 delta), median res, best res and the gap / maxAb / c2 of the best start, count with res < 1e-6, number of
interior end points (gap > 1.05 delta and max|A,b| < 0.95 R) and their best res."""
import sys, re, statistics
print('%-14s %7s %5s %8s %6s %7s %9s %9s %9s %9s %9s %6s %6s %9s' % ('log', 'starts', 'cand', 'cpu_s', 's/st', 'atbar',
      'med_res', 'best_res', 'best_gap', 'best_mAb', 'best_c2', 'r<1e-6', 'n_int', 'best_int'))
for fn in sys.argv[1:]:
    head = open(fn).readline()
    m = re.search(r'delta=([0-9.eE+-]+)', head)
    delta = float(m.group(1)) if m else 0.0
    m = re.search(r' R=([0-9.eE+-]+)', head)
    Rcap = float(m.group(1)) if m else 0.0
    rows = []
    for l in open(fn):
        if not l.startswith('start') or ' res ' not in l:
            continue
        w = l.split()
        d = {w[i]: w[i + 1] for i in range(2, len(w) - 1, 2)}
        rows.append(d)
    if not rows:
        print(fn, 'no starts'); continue
    res = [float(d['res']) for d in rows]
    t = sum(float(d['time']) for d in rows)
    cand = sum(1 for d in rows if d['ok'] == '1')
    atbar = sum(1 for d in rows if delta > 0 and float(d['gap']) < 1.05 * delta)
    inter = [i for i, d in enumerate(rows) if (delta == 0 or float(d['gap']) > 1.05 * delta)
             and (Rcap == 0 or float(d['maxAb']) < 0.95 * Rcap)]
    bint = min((res[i] for i in inter), default=float('nan'))
    k = min(range(len(rows)), key=lambda i: res[i])
    b = rows[k]
    name = fn.split('/')[-1].replace('.log', '')
    print('%-14s %7d %5d %8.0f %6.2f %7d %9.2e %9.2e %9.2e %9.2e %9.2e %6d %6d %9.2e' % (name, len(rows), cand, t, t / len(rows),
          atbar, statistics.median(res), res[k], float(b['gap']), float(b['maxAb']), float(b['c2']),
          sum(1 for r in res if r < 1e-6), len(inter), bint))
