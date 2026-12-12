"""min(N_R, N_gen) = min(N_gen, N_0 + R) on g + h <= 40 (tables T40_*), and equality with the author's tab_bud5/20_S40 (numbers only)."""
def L(p):
    T = {}
    for l in open(p):
        g, h, n = map(int, l.split()); T[g, h] = n
    return T
Tg, T0, Tb = L('tables/T40_stored.txt'), L('tables/T40_bud0.txt'), L('tables/T40_blkhalf.txt')
print('S=40: bud0 == blkhalf:', T0 == Tb)
for R in (1, 2, 3, 5, 10, 20):
    TR = L(f'tables/T40_bud{R}.txt')
    pairs = [k for k in TR if k[0] >= 2 and k[1] >= 2]
    bad = [k for k in pairs if min(TR[k], Tg[k]) != min(Tg[k], T0[k] + R)]
    eqR = sum(TR[k] == T0[k] + R for k in pairs)
    big = [k for k in pairs if TR[k] > Tg[k]]
    other = [k for k in pairs if TR[k] != T0[k] + R]
    print(f'R={R}: {len(pairs)} pairs (g,h>=2); relation fails at {len(bad)}; N_R = N_0 + R at {eqR}; N_R > N_gen at {len(big)}; '
          f'pairs with N_R != N_0 + R (all have N_R = N_gen): {other}')
for R in (5, 20):
    a, m = L(f'../../block_count/res/tab_bud{R}_S40.txt'), L(f'tables/T40_bud{R}.txt')
    c = [k for k in a if k in m]
    print(f'bud{R} S=40: equal to the author\'s table at {sum(a[k] == m[k] for k in c)} of {len(c)} pairs')
