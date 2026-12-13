"""Own recomputation of the round-10 divisor sums (check A).

Newton groups: parsed from the per-branch outputs of the rerun (out-*), with
b = v(h) lower bound ('value'), p = max(0, -v(tau)) per place, times the number m of
geometric places.  All other rows are typed in from the statements in round 10's
README.md and recurrence.md (not from count.py), and b is recomputed from the local
rules: b = 6m - max(0,-v(w)) (+2(-v(cD)) at poles of D with w, s regular), b = 3l for
M = lambda U mod t^l, b = 2 at poles of s (recurrence C), b = v(h) where v(h) and v(tau)
are computed directly.
Columns: X E3 n6 D u T c delta | b p
"""
import sys, re
from pathlib import Path
d = Path(sys.argv[1])
cols = ['X', 'E3', 'n6', 'D', 'u', 'T', 'c', 'delta']
rows = []   # (name, m, orders[8], b, p)
seen = set(); inf_ram = 0; newton_places = 0
for f in sorted(d.glob('out-*')):
    for line in f.read_text().splitlines():
        if ' vals ' not in line:
            continue
        tok = line.split()
        key, idx, m, e = tok[0], int(tok[1]), int(tok[2]), int(tok[3])
        assert (key, idx) not in seen, (key, idx); seen.add((key, idx))
        vals = list(map(int, line.split(' vals ')[1].split(' value ')[0].split()))
        assert len(vals) == 10
        value = int(line.split(' value ')[1].split()[0])
        cert = int(line.split(' cert ')[1].split()[0])
        if ' tau ' in line:
            tau = int(line.split(' tau ')[1].split()[0]); p = max(0, -tau)
            cnt = int(line.split(' count ')[1].split()[0])
            assert cnt == m * tau, line
        else:
            assert ' credit bound ' in line; p = 0
        assert cert == 3 * value - p, line
        if key in ('inf', 'infX'):
            inf_ram += m * e
        newton_places += m
        rows.append((key + str(idx), m, vals[:7] + [vals[9]], value, p))
assert len(seen) == 78, len(seen)
print('Newton branches', len(seen), 'geometric places', newton_places, 'ramification over k=inf', inf_ram)
def add(name, m, X=0, E3=0, n6=0, D=0, u=0, T=0, c=0, delta=0, b=0, p=0):
    rows.append((name, m, [X, E3, n6, D, u, T, c, delta], b, p))
# origin (README "Newton groups and the origin"; round 8)
add('origin', 32, X=3, E3=9, n6=15, D=3, u=12, T=3, c=-2, delta=3, b=36)
# transverse centres
add('ed', 1462, E3=1); add('uc', 1226, u=1); add('ns', 423, n6=1)
add('di', 418, E3=1, D=-1, u=-2, b=6*0 + 2*1)          # pole of cD of order 1, w and s regular
add('ti', 1032, u=1, T=-1, b=6*0 - 1)                    # pole of w = cT of order 1
add('dz', 21 * 6, D=1); add('tz', 52 * 6, T=1)
# normalized moment charts: (name, places, X, m, E3, u at finite D, delta, D infinite?)
for name, n, X, m, E3, u, de, Dinf in [
        ('af', 54, 1, 2, 2, 1, 0, 0), ('onef', 54, 1, 2, 2, 1, 0, 0),
        ('bXf', 126, 0, 1, 3, 3, 1, 0), ('r0f', 132, 0, 1, 3, 3, 1, 0), ('r1f', 132, 0, 1, 3, 3, 1, 0),
        ('xxf', 212, -1, -4, -6, -7, -3, 0), ('xxi', 70, -1, -4, -6, -7, -3, 1),
        ('kif', 185, 0, -4, -9, -7, -1, 0),
        ('kxf', 35, -1, -7, -12, -11, -3, 0), ('kxi', 17, -1, -7, -12, -11, -3, 1)]:
    add(name, n, X=X, E3=E3, n6=m, D=-Dinf, u=u - 2 * Dinf, delta=de, b=6 * m + 2 * Dinf)
# recurrences (recurrence.md)
add('Aq', 40, E3=2, b=3 * 2); add('Aj', 72, E3=1, b=3 * 1); add('Bj', 36, E3=1, u=1, b=3)
add('Bpure', 90, u=1, delta=1, b=3)
add('Cq', 20, E3=2, u=3, b=2); add('Cj', 18, E3=2, u=3, b=2); add('Cpure', 48, u=3, delta=2, b=2)
# arcs at c = infinity (parsed) and the three zero-scale arcs
for l, n in [(1, 9), (5, 9), (6, 18), (0, 3)]:
    r = (d / f'arc-{l}').read_text()
    value = int(r.split(' value ')[1].split()[0]); tau = int(r.split(' tau ')[1].split()[0])
    if l:
        T = int(r.split(' T ')[1].split()[0]); n6v = int(r.split(' n6 ')[1].split()[0])
        add(f'arc{l}', n, n6=n6v, T=T, c=-1, b=value, p=max(0, -tau))
    else:
        add('arc0', n, c=1, b=value, p=max(0, -tau))
# scale-zero branches of round 7: raw lower bounds for v(h)
for n, hb in [(122, 9), (80, 11), (24, 15), (6, 10)]:
    add(f'zero{n}', n, c=1, b=hb)
tot = [0] * 8; B = 0; P = 0
for name, m, o, b, p in rows:
    tot = [x + m * y for x, y in zip(tot, o)]; B += m * b; P += m * p
print('column sums before the remaining delta zeros:', dict(zip(cols, tot)))
assert tot[:7] == [0] * 7 and tot[7] == -264
B += 3 * 264
print('sum b =', B, ' sum p =', P, ' bound deg tau <=', P - 3 * B)
# poles of X and their degree; zeros of X
xp = sum(-m * o[0] for _, m, o, _, _ in rows if o[0] < 0)
xz = sum(m * o[0] for _, m, o, _, _ in rows if o[0] > 0)
print('pole degree of X', xp, ' listed zero degree of X', xz)
# poles of tau and which places carry them
print('places with p>0:', [(nm, m, p) for nm, m, o, b, p in rows if p])
