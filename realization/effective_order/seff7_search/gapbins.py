"""Near-miss statistics of eo7.jl logs by smallest node gap of the end point: for each gap bin, the number of end
points, the number of candidates (res < 1e-10), the smallest res, and the smallest res among end points with
max|A,b| <= 20. Usage: python3 gapbins.py runs/A1.log runs/A2.log ...  (pooled)"""
import sys
bins = [0, 1e-3, 1.5e-3, 3e-3, 1e-2, 3e-2, 1e-1, 1e9]
st = [[0, 0, float('inf'), float('inf')] for _ in bins[:-1]]
pairs = {}
for fn in sys.argv[1:]:
    for l in open(fn):
        if not l.startswith('start') or ' res ' not in l:
            continue
        w = l.split()
        d = {w[i]: w[i + 1] for i in range(2, len(w) - 1, 2)}
        g, r, m = float(d['gap']), float(d['res']), float(d['maxAb'])
        for k in range(len(bins) - 1):
            if bins[k] <= g < bins[k + 1]:
                s = st[k]; s[0] += 1; s[1] += r < 1e-10; s[2] = min(s[2], r)
                if m <= 20:
                    s[3] = min(s[3], r)
        if r < 1e-5:
            pairs[d.get('pair', '?')] = pairs.get(d.get('pair', '?'), 0) + 1
print('%-18s %8s %6s %10s %14s' % ('gap bin', 'ends', 'cand', 'best res', 'best(mAb<=20)'))
for k in range(len(bins) - 1):
    s = st[k]
    print('[%7.1e, %7.1e) %8d %6d %10.2e %14.2e' % (bins[k], bins[k + 1], s[0], s[1], s[2], s[3]))
print('closest pair (i,j) at end points with res < 1e-5:', sorted(pairs.items(), key=lambda x: -x[1]))
