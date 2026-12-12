"""Author's tables: N_R (tab_budR_S40.txt, lines 'g h N') against min(N_stored, N_bud0 + R) from the S80 json tables."""
import json, sys
R = int(sys.argv[1]); base = sys.argv[2]
T0 = json.load(open(f'{base}/bud0_S80_K2500.json'))['T']
Ts = json.load(open(f'{base}/stored_S80_K2500.json'))['T']
n = bad = eqR = 0
for line in open(f'{base}/tab_bud{R}_S40.txt'):
    g, h, v = map(int, line.split())
    if g + h > 40 or g >= len(T0) or h >= len(T0[g]) or T0[g][h] >= 10**9:
        continue
    n += 1
    pred = min(Ts[g][h], T0[g][h] + R)
    eqR += (v == T0[g][h] + R)
    if v != pred:
        bad += 1
        if bad < 5: print('differs', g, h, v, pred)
print(f"R = {R}: pairs {n}; N_R != min(N_stored, N_0 + R) at {bad}; N_R = N_0 + R at {eqR}")
