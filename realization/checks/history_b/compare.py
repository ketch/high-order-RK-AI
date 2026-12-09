"""Compare the plotted state (lower bound, best exact, best numerical per order 1..31, with monotonicity)
implied by my_timeline.py and by figures/history/events.csv at every breakpoint of either.
Usage: python3 -I compare.py <path to events.csv>"""
import csv, sys, datetime as dt
sys.path.insert(0, '.')
import my_timeline as M
def key(s):
    s = s.strip()
    if len(s) == 4: return f'{s}-12-31 23:59'
    if 'T' in s:
        d = dt.datetime.fromisoformat(s).astimezone(dt.timezone(dt.timedelta(hours=3)))
        return d.strftime('%Y-%m-%d %H:%M')
    return s
mine = [(key(t), k, d, s) for t, k, d, s in M.T]
ev = []
for r in csv.DictReader(l for l in open(sys.argv[1]) if not l.startswith('#')):
    k = {'lower_bound': 'L', 'exact_method': 'E', 'numerical_method': 'N'}.get(r['kind'])
    if k: ev.append((key(r['datetime']), k, {int(r['order']): int(r['stages'])}, r['event']))
def state(T, t):
    L, E, N = {}, {}, {}
    for tt, k, d, s in T:
        if tt > t: continue
        for p, v in d.items():
            D = {'L': L, 'E': E, 'N': N}[k]
            D[p] = (max if k == 'L' else min)(D.get(p, v), v)
    out = {}
    for p in range(1, 32):
        l = max([v for q, v in L.items() if q <= p], default=None)
        e = min([v for q, v in E.items() if q >= p], default=None)
        n = min([v for q, v in N.items() if q >= p], default=None)
        out[p] = (l, e, n)
    return out
times = sorted({t for t, *_ in mine} | {t for t, *_ in ev})
prev = None
for t in times:
    a, b = state(mine, t), state(ev, t)
    diff = [(p, a[p], b[p]) for p in range(1, 32) if a[p] != b[p]]
    sig = str(diff)
    if sig != prev:
        print(t, 'AGREE' if not diff else 'DIFF ' + '; '.join(f'p={p} mine(L,E,N)={x} events={y}' for p, x, y in diff))
    prev = sig
