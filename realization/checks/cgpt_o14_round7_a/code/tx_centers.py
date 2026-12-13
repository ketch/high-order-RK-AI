"""Follow the n1 = n2 = 0 centers with T = X at the center (k = 1/2) found by zero_search.py, with the original
equations: order of tau and of T - X in c.  Usage: python3 tx_centers.py CODE_DIR RESULTS.jsonl..."""
import sys, json
import mpmath as mp
from follow import model, newton, slope
M = model(sys.argv[1] + '/iib_eqs.json')
seen = []
for f in sys.argv[2:]:
    for l in open(f):
        d = json.loads(l)
        if d['system'] != 'B' or d['guards']['TmX'] > 1e-30 or d['guards']['DmX'] < 1e-30:
            continue
        x0 = [mp.mpc(*[mp.mpf(q) for q in d[v].replace(' ', '').strip('()').replace('e-', 'E').replace('-', ' -').replace('+', ' ').replace('E', 'e-').replace('j', '').split()]) for v in ('k', 'X', 'D')]
        if any(max(abs(x0[i] - y[i]) for i in range(3)) < 1e-20 for y in seen):
            continue
        seen.append(x0)
        ph = mp.expj(0.7); pts = []; x = x0
        for e in (mp.mpf(10) ** -5, mp.mpf(10) ** -6, mp.mpf(10) ** -7):
            x, r = newton(M, x, e * ph)
            st = M.state(*x, e * ph)
            pts.append((e * ph, x, M.tau(st['f'], st['z']), st['T'] - x[1]))
        sl = lambda i: [round(float(slope(pts[j][i], pts[j + 1][i], pts[j][0], pts[j + 1][0])), 4) for j in range(2)]
        print('center k', mp.nstr(x0[0], 8), 'X', mp.nstr(x0[1], 8), 'D', mp.nstr(x0[2], 8), 's', d['s'][:12],
              '| tau order', sl(2), 'T-X order', sl(3))
