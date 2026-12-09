"""Summarize psearch.jl logs: one line per log file (p, conditions, profile, stages, start kind, starts, successes,
solver seconds, best residual among failures with its max coefficient).
Usage: python3 summarize.py LOGDIR [LOGDIR ...]"""
import glob, os, re, sys
rows = []
for d in sys.argv[1:]:
    for f in sorted(glob.glob(os.path.join(d, 'log_*.txt'))):
        head = open(f).readline()
        m = re.search(r'p=(\d+)(_lin)? widths=\[([\d, ]+)\] s=(\d+).*start=(\S+)', head)
        if not m: continue
        p, lin, w, s, sk = int(m.group(1)), bool(m.group(2)), m.group(3).replace(', ', ''), int(m.group(4)), m.group(5)
        n = succ = 0; t = 0.0; bestfail = None
        for l in open(f):
            if l.startswith('#'): continue
            x = l.split()
            if len(x) < 7: continue
            n += 1; succ += int(x[1]); t += float(x[5]) if x[5] != 'NaN' else 0.0
            if x[1] == '0' and x[2] != 'NaN':
                r, c = float(x[2]), float(x[3])
                if bestfail is None or r < bestfail[0]: bestfail = (r, c)
        if sk.startswith('files='): sk = 'proj'
        rows.append((p, 'lin' if lin else 'all', w, s, sk, n, succ, t, bestfail, os.path.basename(d.rstrip('/'))))
print('| p | trees | profile n_1..n_(p-1) | stages | starts kind | starts | successes | solver s | best failure (res, max coef) | dir |')
print('|---|---|---|---|---|---|---|---|---|---|')
for p, tr, w, s, sk, n, succ, t, bf, d in rows:
    bfs = '%.1e, %.0f' % bf if bf else '-'
    print(f'| {p} | {tr} | {w} | {s} | {sk} | {n} | {succ} | {t:.0f} | {bfs} | {d} |')
