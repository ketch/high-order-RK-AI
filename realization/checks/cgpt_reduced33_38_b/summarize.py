"""Summary tables of the logs of own_trees.jl, forest_random.py and the series tests (checker B). Run in this folder."""
import re, os
num = float
F = ['s209', 's126', 's134', 's140', 's148', 's157', 's166', 'c143']
def rd(n):
    return open(n).read() if os.path.exists(n) else None

print('main: own EX max|d| (1..15) | EX excl0 | own RS max|d| (1..p) | RS excl0 (1..p) | own p+1 min|d| | p+1 excl0/tested | bush p+1 | max|a| | forest 1..p / p+1 | series300 1..p / p+1 min | series200 1..p / p+1 min')
for n in F:
    L = rd('logs/own_%s.log' % n)
    if not L or 'done' not in L: print(n, 'own incomplete'); continue
    p = int(re.search(r'claimed order (\d+)', L).group(1))
    ex = re.findall(r'EX order +\d+ .*?max\|d\| <= (\S+) .*?excl0 (\d+)', L)
    rs = {int(o): (num(a), num(b), int(e), int(t), m) for o, t, a, b, e, m in
          re.findall(r'RS order +(\d+) tested +(\d+) .*?max\|d\| <= (\S+) .*?min\|d\| >= (\S+)  excl0 (\d+)  bush d in \[(\S+),', L)}
    mx = re.search(r'max \|a\| = (\S+)', L).group(1)
    out = [n, 'p=%d' % p, '%.1e' % max(num(a) for a, e in ex), str(sum(int(e) for a, e in ex)),
           '%.1e' % max(rs[o][0] for o in range(1, p + 1)), str(sum(rs[o][2] for o in range(1, p + 1))),
           '%.1e' % rs[p + 1][1], '%d/%d' % (rs[p + 1][2], rs[p + 1][3]), rs[p + 1][4], mx]
    f = rd('logs/forest_%s.log' % n)
    if f and ':' in f:
        v = f.split(':')[1].split(); out.append('%.1e / %s' % (max(num(x) for x in v[:p]), v[p]))
    else: out.append('-')
    for d in ('300', '200'):
        S = rd('logs/series%s_%s.log' % (d, n))
        rows = [l.split(':')[1].split() for l in (S or '').splitlines() if l.startswith('system')]
        out.append('%.1e / %.1e' % (max(num(x) for r in rows for x in r[:p]), min(num(r[p]) for r in rows)) if rows else '-')
    print(' | '.join(out))

print('\nnegative controls (one entry + 1e-60): own RS max|d| 1..p | own EX max|d| 1..10 | forest max 1..p | series300 max 1..p')
for n in F[:-1]:
    L = rd('logs/pown_%s.log' % n)
    if not L or 'done' not in L: print(n, 'incomplete'); continue
    p = int(re.search(r'claimed order (\d+)', L).group(1))
    rs = {int(o): num(a) for o, a in re.findall(r'RS order +(\d+) .*?max\|d\| <= (\S+)', L)}
    ex = [num(a) for a in re.findall(r'EX order +\d+ .*?max\|d\| <= (\S+)', L)]
    first = min(o for o in rs if rs[o] > 1e-40) if any(rs[o] > 1e-40 for o in rs) else None
    out = [n, '%.1e' % max(rs[o] for o in range(1, p + 1)), '%.1e' % max(ex), 'first RS order with |d| > 1e-40: %s' % first]
    f = rd('logs/pforest_%s.log' % n)
    out.append('%.1e' % max(num(x) for x in f.split(':')[1].split()[:p]) if f and ':' in f else '-')
    S = rd('logs/pseries300_%s.log' % n)
    rows = [l.split(':')[1].split() for l in (S or '').splitlines() if l.startswith('system')]
    out.append('%.1e' % max(num(x) for r in rows for x in r[:p]) if rows else '-')
    print(' | '.join(out))

print('\nstated-error balls: relerr | orders 1..p: enclosures excluding 0 / tested, max radius | order p+1: excl0/tested, min|d| | bush p+1 enclosure')
for n in F[:-1]:
    L = rd('logs/claim_%s.log' % n)
    if not L or 'done' not in L: print(n, 'incomplete'); continue
    p = int(re.search(r'claimed order (\d+)', L).group(1)); e = re.search(r'input relerr (\S+)', L).group(1)
    ex = re.findall(r'EX order +\d+ trees +(\d+) .*?max radius (\S+) .*?excl0 (\d+)', L)
    rs = {int(o): (int(t), num(r), num(b), int(x), m, mm) for o, t, r, b, x, m, mm in
          re.findall(r'RS order +(\d+) tested +(\d+) .*?max radius (\S+) .*?min\|d\| >= (\S+)  excl0 (\d+)  bush d in \[(\S+), (\S+)\]', L)}
    tested = sum(int(t) for t, r, x in ex) + sum(rs[o][0] for o in range(1, p + 1))
    excl = sum(int(x) for t, r, x in ex) + sum(rs[o][3] for o in range(1, p + 1))
    rad = max([num(r) for t, r, x in ex] + [rs[o][1] for o in range(1, p + 1)])
    print(n, e, '| %d / %d, %.1e | %d/%d, %.1e | [%s, %s]' % (excl, tested, rad, rs[p + 1][3], rs[p + 1][0], rs[p + 1][2], rs[p + 1][4], rs[p + 1][5]))
