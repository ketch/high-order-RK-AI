"""Parts (1) and (2): verify a stored tableau exactly.
Usage: python3 verify_stored.py FILE P ORDER
Checks: strictly lower triangular (reader asserts), classical order exactly ORDER (all trees of order <= ORDER
hold exactly; report how many of order ORDER+1 fail), depth = ORDER, a schedule of my own (EDF list schedule)
in ORDER steps on P processors, verified; counting lower bound for this tableau; stages unused (b_i = 0 and no
stage depends on them) and duplicate stages (identical rows of A).
Controls run first: tree counts against OEIS A000081, classical RK4 has order exactly 4."""
import sys, time
from fractions import Fraction as Fr
from rkx import trees_by_order, order_report, levels, edf_schedule, check_schedule, counting_bound, read_tableau

t0 = time.time()
path, P, p = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
T = trees_by_order(p + 1)
A000081 = [1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842, 4766, 12486, 32973]
assert [len(T[n]) for n in range(1, p + 2)] == A000081[:p + 1]
print('tree counts', [len(T[n]) for n in range(1, p + 2)], '= A000081; trees of order <=', p, ':',
      sum(len(T[n]) for n in range(1, p + 1)))
# positive/negative control: RK4
A4 = {1: {0: Fr(1, 2)}, 2: {1: Fr(1, 2)}, 3: {2: Fr(1)}}
b4 = [Fr(1, 6), Fr(1, 3), Fr(1, 3), Fr(1, 6)]
r4 = order_report(4, A4, b4, T, 5)
assert all(r4[n][0] == r4[n][1] for n in range(1, 5)) and r4[5][1] < r4[5][0], r4
print('control RK4:', r4)

s, A, b, header = read_tableau(path)
print(path, ': s =', s)
rep = order_report(s, A, b, T, p + 1)
for n in range(1, p + 2):
    print(f'  order {n}: {rep[n][0]} trees, {rep[n][1]} hold exactly')
allok = all(rep[n][0] == rep[n][1] for n in range(1, p + 1))
print('classical order >=', p, ':', allok, '; order', p + 1, 'trees failing:', rep[p + 1][0] - rep[p + 1][1])
assert allok and rep[p + 1][1] < rep[p + 1][0]
lev = levels(s, A)
depth = max(lev) + 1
sizes = [lev.count(k) for k in range(depth)]
print('depth', depth, 'level sizes', sizes)
assert depth == p
assert sum(1 for i in range(s) if not A.get(i)) == 1, 'only stage 1 has an empty row'
used = set(j for r in A.values() for j, v in r.items() if v != 0)
unused = [i + 1 for i in range(s) if b[i] == 0 and i not in used]
rows = {}
dups = []
for i in range(s):
    key = tuple(sorted(A.get(i, {}).items()))
    if key in rows:
        dups.append((rows[key] + 1, i + 1))
    rows[key] = i
print('stages with b_i = 0 that no stage uses:', unused, '; pairs of identical stages:', dups)
print('nonzero b:', sum(1 for x in b if x != 0), 'of', s, '; sum b =', sum(b), '; max |a_ij| =',
      max(abs(v) for r in A.values() for v in r.values()), '; max |b_i| =', max(abs(x) for x in b))
step = edf_schedule(s, A, p, P)
assert step is not None, 'EDF schedule failed'
width = check_schedule(s, A, step, p, P)
print('own schedule (EDF), steps by stage:', step)
print('widths', width, '-> processors', max(width), '; counting lower bound ceil((s-1)/(p-1)) =', counting_bound(s, p))
for k in range(p):
    print(f'  step {k}: stages', [i + 1 for i in range(s) if step[i] == k])
print(f'time {time.time() - t0:.1f} s')
