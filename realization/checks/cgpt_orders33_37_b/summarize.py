"""Summary table of the logs of own_trees.jl, forest_random.py and the series tests (checker B). Run in this folder."""
import re, glob
def num(x): return float(x)
print('file | own: EX max|d| (orders 1..15) | own: RS max|d| (orders 1..p) | own: order p+1 min|d| | bush defect p+1 | forest max (1..p) | forest p+1 | series dps200 max (1..p) | series dps200 p+1 min | series dps100 max (1..p)')
for n in ['s127', 's128', 's143', 's158', 's174', 's191']:
    L = open('logs/own_%s.log' % n).read()
    p = int(re.search(r'claimed order (\d+)', L).group(1))
    ex = [num(m) for m in re.findall(r'EX order +\d+ .*?max\|d\| <= (\S+)', L)]
    rs = {int(o): (num(a), num(b), m) for o, a, b, m in re.findall(r'RS order +(\d+) .*?max\|d\| <= (\S+) .*?min\|d\| >= (\S+)  bush d in \[(\S+),', L)}
    f = open('logs/forest_%s.log' % n).read().split(':')[1].split()
    s2 = [l.split(':')[1].split() for l in open('logs/series200_%s.log' % n) if l.startswith('system')]
    s1 = [l.split(':')[1].split() for l in open('logs/series100_%s.log' % n) if l.startswith('system')]
    print(n, '| %.1e | %.1e | %.1e | %s | %.1e | %s | %.1e | %.1e | %.1e' % (max(ex), max(rs[o][0] for o in range(1, p+1)), rs[p+1][1], rs[p+1][2],
          max(num(x) for x in f[:p]), f[p], max(num(x) for r in s2 for x in r[:p]), min(num(r[p]) for r in s2), max(num(x) for r in s1 for x in r[:p])))
print()
ENTRY = {'s127': 'a(63,46)', 's128': 'a(64,46)', 's143': 'a(71,24)', 's158': 'a(79,30)', 's174': 'a(87,30)', 's191': 'a(94,88)'}
print('negative controls (one entry + 1e-60): own RS max|d| orders 1..p | own EX order 2 | forest max 1..p | series dps200 max 1..p | series dps100 max 1..p')
for n in ['s127', 's128', 's143', 's158', 's174', 's191']:
    L = open('logs/pown_%s.log' % n).read()
    p = int(re.search(r'claimed order (\d+)', L).group(1))
    rs = {int(o): num(a) for o, a in re.findall(r'RS order +(\d+) .*?max\|d\| <= (\S+)', L)}
    ex2 = num(re.search(r'EX order  2 .*?max\|d\| <= (\S+)', L).group(1))
    f = open('logs/pforest_%s.log' % n).read().split(':')[1].split()
    s2 = [l.split(':')[1].split() for l in open('logs/pseries200_%s.log' % n) if l.startswith('system')]
    s1 = [l.split(':')[1].split() for l in open('logs/pseries100_%s.log' % n) if l.startswith('system')]
    print(n, ENTRY[n], '| %.1e | %.1e | %.1e | %.1e | %.1e' % (max(rs[o] for o in range(1, p+1)), ex2, max(num(x) for x in f[:p]), max(num(x) for r in s2 for x in r[:p]), max(num(x) for r in s1 for x in r[:p])))
print()
print('claimed-error balls: order p-1, p max radius | order p+1 min|d| | bush p+1')
for n in ['s127', 's128', 's143', 's158', 's174', 's191']:
    L = open('logs/claim_%s.log' % n).read()
    p = int(re.search(r'claimed order (\d+)', L).group(1)); e = re.search(r'input relerr (\S+)', L).group(1)
    rs = {int(o): (num(a), num(b), m, mm) for o, a, b, m, mm in re.findall(r'RS order +(\d+) .*?max\|d\| <= (\S+) .*?min\|d\| >= (\S+)  bush d in \[(\S+), (\S+)\]', L)}
    print(n, e, '| %.1e %.1e | %.1e | [%s, %s]' % (rs[p-1][0], rs[p][0], rs[p+1][1], rs[p+1][2], rs[p+1][3]))
