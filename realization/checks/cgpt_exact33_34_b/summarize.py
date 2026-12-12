"""Summary tables of the logs of own_trees.jl, forest_random.py and the 200-digit series test (check B of
cgpt/exact33-34). Run in this folder: python3 summarize.py (reads logs/)."""
import re
NAMES = ['A33t_1', 'A33t_2', 'A33u_1', 'B34a_1', 'B34a_59']
README_BUSH = {'A33t_1': '+4.65465792e-13', 'A33t_2': '+4.62491614e-13', 'A33u_1': '-1.02749634e-13',
               'B34a_1': '+1.43385672e-16', 'B34a_59': '-9.13883262e-16'}
num = float


def own(path):
    L = open(path).read()
    p = int(re.search(r'claimed order (\d+)', L).group(1))
    nex = int(re.search(r'exhaustive through (\d+)', L).group(1))
    ex = [num(m) for m in re.findall(r'EX order +\d+ .*?max\|d\| <= (\S+)', L)]
    rs = {int(o): (num(a), num(r), num(b), lo, hi) for o, a, r, b, lo, hi in
          re.findall(r'RS order +(\d+) .*?max\|d\| <= (\S+)  max radius (\S+)  min\|d\| >= (\S+)  bush d in \[(\S+), (\S+)\]', L)}
    assert 'done' in L, path + ' did not finish'
    assert len(ex) == nex, path
    return L, p, nex, ex, rs


def forest(path):
    L = open(path).read()
    assert 'largest relative defects' in L, path
    return [num(x) for x in L.split('largest relative defects')[1].split(':')[1].split()]


def series(path):
    rows = [[num(x) for x in l.split(':')[1].split()] for l in open(path) if l.startswith('system')]
    assert len(rows) == 3, path
    return rows


print('Main checks on the new 150-digit exports [own: Arb balls, 1000 bits]')
print('file | own EX max|d| (all trees 1..nex) | own RS max|d| 1..p | own max radius | own p+1 min|d| | bush d at p+1 (own) | README bush | forest 1..p / p+1 | series200 1..p / p+1 min')
for n in NAMES:
    L, p, nex, ex, rs = own('logs/own_new_%s.log' % n)
    f = forest('logs/forest_new_%s.log' % n); s2 = series('logs/series200_new_%s.log' % n)
    print('%s | %.1e (1..%d) | %.1e | %.1e | %.1e | [%s, %s] | %s | %.1e / %.1e | %.1e / %.1e' % (
        n, max(ex), nex, max(rs[o][0] for o in range(1, p + 1)), max(rs[o][1] for o in rs), rs[p + 1][2], rs[p + 1][3], rs[p + 1][4],
        README_BUSH[n], max(f[:p]), f[p], max(x for r in s2 for x in r[:p]), min(r[p] for r in s2)))
    print('    structure:', ' | '.join(l for l in L.splitlines()[1:10] if l.startswith(('stages', 'entries', 'listed', 'nonzero', 'stages whose', 'stages unused', 'max |a|'))))
print()
print('Archived 110-digit tableaux, same programs')
print('file | own EX max|d| | own RS max|d| 1..p | own p+1 min|d| | bush p+1 | forest 1..p / p+1 | series200 1..p / p+1 min')
for n in NAMES:
    L, p, nex, ex, rs = own('logs/own_old_%s.log' % n)
    f = forest('logs/forest_old_%s.log' % n); s2 = series('logs/series200_old_%s.log' % n)
    print('%s | %.1e (1..%d) | %.1e | %.1e | [%s, %s] | %.1e / %.1e | %.1e / %.1e' % (
        n, max(ex), nex, max(rs[o][0] for o in range(1, p + 1)), rs[p + 1][2], rs[p + 1][3], rs[p + 1][4],
        max(f[:p]), f[p], max(x for r in s2 for x in r[:p]), min(r[p] for r in s2)))
print()
print('Per-order own RS max|d| (orders 1..p), new vs archived, every 4th order')
for n in NAMES:
    _, p, _, _, rn = own('logs/own_new_%s.log' % n); _, _, _, _, ro = own('logs/own_old_%s.log' % n)
    print(n, ' '.join('%d:%.0e/%.0e' % (o, rn[o][0], ro[o][0]) for o in range(2, p + 1, 4)))
print()
print('Stated error bound as balls (x +/- E max(1,|x|)): orders p-1, p max|d| (radius-dominated) | order p+1 min|d| | bush p+1')
for n in NAMES:
    L, p, nex, ex, rs = own('logs/claim_%s.log' % n)
    e = re.search(r'input relerr (\S+)', L).group(1)
    print('%s E=%s | %.1e %.1e | %.1e | [%s, %s] | tested at p+1: %s' % (n, e, rs[p - 1][0], rs[p][0], rs[p + 1][2], rs[p + 1][3], rs[p + 1][4],
          re.search(r'RS order +%d tested +(\d+)' % (p + 1), L).group(1)))
print()
ENTRY = {'A33t_1': 'a(100,75)', 'A33t_2': 'a(100,75)', 'A33u_1': 'a(101,71)', 'B34a_1': 'a(94,77)', 'B34a_59': 'a(99,77)'}
print('Negative controls (one entry + 1e-60): own RS max|d| 1..p | own EX max|d| 1..nex | forest 1..p | series200 1..p')
for n in NAMES:
    L, p, nex, ex, rs = own('logs/pown_%s.log' % n)
    f = forest('logs/pforest_%s.log' % n); s2 = series('logs/pseries200_%s.log' % n)
    first = min(o for o in range(1, p + 1) if rs[o][0] > 1e-90)
    print('%s %s | %.1e (first order above 1e-90: %d) | %.1e | %.1e | %.1e' % (n, ENTRY[n], max(rs[o][0] for o in range(1, p + 1)), first, max(ex),
          max(f[:p]), max(x for r in s2 for x in r[:p])))
print()
L, p, nex, ex, rs = own('logs/own_rk4.log')
print('Control RK4: EX max|d| orders 1..4 %.1e; order 5 min|d| %.1e' % (max(ex[:4]), rs[5][2]))
