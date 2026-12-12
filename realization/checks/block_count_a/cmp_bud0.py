"""Compare the author's bud0 table (res/bud0_S80_K2500.json, key T[g][h]) with the hand bound B(g,h) and with this
check's relaxed DP (handbound.dp_max with e = [X != 0]), which must be >= the count (fewer rules)."""
import json, sys
from handbound import B, dp_max
d = json.load(open(sys.argv[1]))
T = d['T']
viol = []; n = 0; nlow = 0
for g in range(1, len(T)):
    for h in range(1, len(T[g])):
        if g + h > 80 or T[g][h] >= 10**9:
            continue
        n += 1
        if T[g][h] > B(g, h):
            viol.append((g, h, T[g][h], B(g, h)))
        if g + h <= 22 and T[g][h] > dp_max(g, h, True):
            nlow += 1
            print('count above relaxed DP:', g, h, T[g][h], dp_max(g, h, True))
print(f"pairs compared: {n}; above hand bound: {len(viol)} {viol[:5]}; above relaxed DP (g+h<=22): {nlow}")
for (g, h) in [(10, 10), (20, 20), (30, 40)]:
    print((g, h), 'bud0 =', T[g][h], ' g^2+gh+h-1 =', g*g + g*h + h - 1, ' B =', B(g, h))
