"""Distribution of the number of levels at which a stage is new as a rho (cut interval [L_s, h_s], rho-new at
L_s..h_s-2), for stages with h_s <= K - 3 (away from the cap at K). usage: python3 -B rho_len.py FILES"""
import sys
from collections import Counter
import pairs

tot = Counter()
for f in sys.argv[1:]:
    try:
        K, n, c, h, levels = pairs.level_data(f)
    except ValueError:
        continue
    loc = Counter()
    for s in range(1, n):
        if h[s] > K - 3 or h[s] < 3:
            continue
        nr = sum(1 for L in levels if L['ev'][s] == 'r+')
        loc[nr] += 1
        tot[nr] += 1
    print(f.split('/')[-1], K, n, sorted(loc.items()), flush=True)
print("TOTAL rho-new levels per stage (h_s <= K-3):", sorted(tot.items()))
