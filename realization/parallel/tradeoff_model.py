# Depth/processor tradeoff inside the construction family of realization/quadratic/lower/NOTES.md (heuristic model):
# a block (a, h) raises the degree e -> e+a with h layers (depth +h, level widths h,1,...,h-1, h(h+1)/2 stages),
# allowed if r(r+1)/2 >= e+a with r = h-a+1; an Euler step e -> e+1 adds e+1 stages on one level (depth +1, width e+1).
# Order p = k+1, depth = 1 + sum of depth increments. For each depth budget D: least max width, and least stages.
import sys, math
def r_min(v):
    r = 1
    while r*(r+1)//2 < v: r += 1
    return r
for p in map(int, sys.argv[1:]):
    k = p - 1
    INF = (10**9, 10**9)
    # best[e][d] = (maxwidth, stages) lexicographic min, d = depth used so far (excluding stage 1's level)
    Dmax = 2*p + 5
    best = [[INF]*(Dmax+1) for _ in range(k+1)]
    best[0][0] = (1, 1)
    for e in range(k+1):
        for d in range(Dmax+1):
            W, S = best[e][d]
            if W >= 10**9: continue
            # Euler step
            if e+1 <= k and d+1 <= Dmax:
                cand = (max(W, e+1), S+e+1)
                if cand < best[e+1][d+1]: best[e+1][d+1] = cand
            for a in range(1, k-e+1):
                r = r_min(e+a); h = a + r - 1
                if d+h > Dmax: continue
                cand = (max(W, h), S + h*(h+1)//2)
                if cand < best[e+a][d+h]: best[e+a][d+h] = cand
    out = []
    bestsofar = INF
    for d in range(Dmax+1):
        if best[k][d] < bestsofar:
            bestsofar = best[k][d]; out.append((d+1, bestsofar))
    print(f"p={p}: (depth, (max level width, stages)) Pareto points:", out[:1] + out[1:][::max(1,len(out)//8)] + out[-1:])
