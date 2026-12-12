"""cmp_nr.py (check B of pair_bound): compare tables N_R(g,h) (g + h <= S, from bud_count) with min(N_gen, N_0 + R),
N_gen = stored, N_0 = bud0 (also from bud_count at S, and checked against check B of block_count's T_stored_80 / T_bud0_80).
Only pairs g, h >= 2 are used by the count.  Reports, per R: pairs where N_R < formula (formula not sharp; the DP is still
valid) and pairs where N_R > formula (the DP of pair_bound Section 4 would be invalid there).
usage: python3 -B cmp_nr.py S TABDIR R1 R2 ..."""
import sys
S, D = int(sys.argv[1]), sys.argv[2]
def load(p):
    T = {}
    for l in open(p):
        g, h, n = map(int, l.split())
        if g >= 2 and h >= 2: T[g, h] = n
    return T
Tg, T0 = load(f'{D}/T_stored_{S}.txt'), load(f'{D}/T_bud0_{S}.txt')
ref_g, ref_0 = load('../block_count_b/tables/T_stored_80.txt'), load('../block_count_b/tables/T_bud0_80.txt')
assert all(Tg[k] == ref_g[k] and T0[k] == ref_0[k] for k in Tg), 'stored/bud0 differ from the S=80 tables'
print('stored and bud0 at S agree with the S = 80 tables on', len(Tg), 'pairs')
over = 0
for R in map(int, sys.argv[3:]):
    TR = load(f'{D}/T_bud{R}_{S}.txt')
    assert set(TR) == set(Tg)
    lo = [(k, TR[k], min(Tg[k], T0[k] + R)) for k in TR if TR[k] < min(Tg[k], T0[k] + R)]
    hi = [(k, TR[k], min(Tg[k], T0[k] + R)) for k in TR if TR[k] > min(Tg[k], T0[k] + R)]
    mono = [k for k in TR if TR[k] > Tg[k]]
    over += len(hi)
    print(f'R={R}: pairs {len(TR)}; N_R < formula: {len(lo)} {lo[:4]}; N_R > formula: {len(hi)} {hi[:4]}; N_R > N_gen: {len(mono)}')
print('total pairs with N_R > min(N_gen, N_0 + R):', over)
