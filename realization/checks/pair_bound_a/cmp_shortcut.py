"""Test of the shortcut N_R(g,h) = min(N_gen(g,h), N_0(g,h) + R) used by pair_bound/budget_dp.py for every R.
For the budget DP to give valid (conditional) lower bounds only N_R <= N_0 + R is needed (a level with actual excess
E must satisfy k <= N_E, and the DP admits it iff k <= N_0 + E).  Raw tables of the copied count_big.cpp (scenarios
bud0, budR, stored) for g + h <= 40, R as available in tables/ (files tab_budR_S40.txt, lines "g h N").
usage: python3 -B cmp_shortcut.py TABLEDIR"""
import sys
import re
from pathlib import Path

d = Path(sys.argv[1])


def read(f):
    T = {}
    for line in open(f):
        g, h, v = map(int, line.split())
        T[(g, h)] = v
    return T


T0 = read(d / 'tab_bud0_S40.txt')
Tg = read(d / 'tab_budstored_S40.txt')
Rs = sorted(int(m.group(1)) for f in d.glob('tab_bud*_S40.txt') if (m := re.match(r'tab_bud(\d+)_S40', f.name)))
print('R values:', Rs)
for R in Rs:
    if R == 0:
        continue
    TR = read(d / f'tab_bud{R}_S40.txt')
    if set(TR) != set(T0):
        print('R', R, 'incomplete table', len(TR), len(T0))
        continue
    above = [(k, TR[k], T0[k] + R) for k in TR if k[0] >= 2 and k[1] >= 2 and TR[k] > T0[k] + R]
    neq = [k for k in TR if k[0] >= 2 and k[1] >= 2 and TR[k] != min(Tg[k], T0[k] + R)]
    over_gen = [k for k in TR if TR[k] > Tg[k]]
    print(f'R {R}: pairs g,h >= 2: {sum(1 for k in TR if k[0] >= 2 and k[1] >= 2)}; N_R > N_0 + R: {len(above)} {above[:3]}; '
          f'N_R != min(N_gen, N_0 + R): {len(neq)} {neq[:5]}; N_R > N_gen: {len(over_gen)}')
