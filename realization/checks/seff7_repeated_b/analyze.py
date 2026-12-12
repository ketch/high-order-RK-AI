"""Summaries of rsearch.jl logs (check B of seff7_repeated).
usage: python3 analyze.py [-t THR] LOG...  (plain or .log.gz)
Per run: starts, candidates (res < 1e-10 and |c_i - c_j| < 1e-10), CPU s, best res with |c_i - c_j|, other gap,
closest other pair and max|A,b|; number of end points with res < THR (default 1e-6) and their closest other pairs
(top 5; "*" marks a pair sharing a stage with the prescribed pair, i.e. a triple node); best res among end points
away from both barriers (other gap > 1.05e-3 and max|A,b| < 95) and with other gap >= 3e-3."""
import sys, collections, re, gzip
args = sys.argv[1:]
thr = 1e-6
if args and args[0] == '-t':
    thr = float(args[1]); args = args[2:]
for fn in args:
    rows = []
    pi = pj = None
    for l in (gzip.open(fn, 'rt') if fn.endswith('.gz') else open(fn)):
        if l.startswith('# rsearch.jl'):
            w = l.split()
            pi, pj = int(w[5]), int(w[6])
            continue
        if l.startswith('#'):
            continue
        a, c = l.split('|')
        w = a.split()
        rows.append(dict(res=float(w[1]), con=float(w[2]), gapo=float(w[3]), pr=(int(w[4]), int(w[5])),
                         mx=float(w[6]), secs=float(w[8]), c=[float(v) for v in c.split()]))
    if not rows:
        print(fn, 'no starts'); continue
    name = fn.split('/')[-1].split('.')[0]
    cand = [r for r in rows if r['res'] < 1e-10 and r['con'] < 1e-10]
    b = min(rows, key=lambda r: r['res'])
    near = [r for r in rows if r['res'] < thr]
    cnt = collections.Counter(r['pr'] for r in near)
    def lab(p):
        return '(%d,%d)%s' % (p[0], p[1], '*' if (set(p) & {pi, pj}) else '')
    top = ' '.join('%s:%d' % (lab(p), n) for p, n in cnt.most_common(5))
    inter = [r for r in rows if r['gapo'] > 1.05e-3 and r['mx'] < 95]
    bi = min(inter, key=lambda r: r['res']) if inter else None
    g3 = [r for r in rows if r['gapo'] >= 3e-3]
    b3 = min(g3, key=lambda r: r['res']) if g3 else None
    print('%-9s pair (%d,%d) starts %5d cand %3d cpu %5.0f | best %.2e con %.1e gapo %.2e %s maxAb %.1f | res<%.0e: %4d [%s]'
          % (name, pi, pj, len(rows), len(cand), sum(r['secs'] for r in rows), b['res'], b['con'], b['gapo'], lab(b['pr']),
             b['mx'], thr, len(near), top))
    print('%-9s   interior best %s; gap>=3e-3 best %s' % ('',
          ('%.2e (gapo %.2e %s maxAb %.1f)' % (bi['res'], bi['gapo'], lab(bi['pr']), bi['mx'])) if bi else '-',
          ('%.2e (gapo %.2e %s maxAb %.1f)' % (b3['res'], b3['gapo'], lab(b3['pr']), b3['mx'])) if b3 else '-'))
