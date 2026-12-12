"""Per-run statistics of eo7r.jl logs and refrep.jl outputs. Usage: python3 progress.py runs/
Columns: starts, candidates (res < 1e-10), CPU s, best res (with its gap to other pairs and max|A,b|),
number of end points with res < 1e-6, refined: genuine (< 1e-60 with quadratic phase) / refined lines,
genuine with sd > 1e-20 (irreducible repeated node)."""
import sys, os, glob, re
d = sys.argv[1]
print('%-7s %6s %5s %7s %9s %9s %9s %6s %10s %8s' % ('run', 'starts', 'cand', 'cpu_s', 'best_res', 'b_gap', 'b_maxAb',
      'r<1e-6', 'gen/ref', 'irred'))
for fn in sorted(glob.glob(os.path.join(d, '*.log'))):
    rows = []
    for l in open(fn):
        if not l.startswith('start') or ' res ' not in l:
            continue
        w = l.split()
        rows.append({w[i]: w[i + 1] for i in range(2, len(w) - 1, 2)})
    name = os.path.basename(fn)[:-4]
    if not rows:
        print('%-7s no starts' % name); continue
    res = [float(r['res']) for r in rows]
    k = min(range(len(rows)), key=lambda i: res[i])
    cand = sum(1 for r in rows if r['ok'] == '1')
    t = sum(float(r['time']) for r in rows)
    ref = fn[:-4] + '.sol.rrefout'
    gr = '-'; irr = '-'
    if os.path.exists(ref):
        n = g = ir = 0
        for l in open(ref):
            if not l.startswith('line'):
                continue
            n += 1
            m = re.search(r'genuine (\d) quad (\d).* sd ([0-9.e+-]+)', l)
            if m and m.group(1) == '1' and m.group(2) == '1':
                g += 1
                ir += float(m.group(3)) > 1e-20
        gr = '%d/%d' % (g, n); irr = str(ir)
    print('%-7s %6d %5d %7.0f %9.2e %9.2e %9.2e %6d %10s %8s' % (name, len(rows), cand, t, res[k], float(rows[k]['gap']),
          float(rows[k]['maxAb']), sum(1 for r in res if r < 1e-6), gr, irr))
