"""Heuristic counts for explicit methods joined by Theorem E (and F): see NOTES.md, Section 3.
A seed is a method of order q with M[q] stages and its endpoint. u_j = dim U(j) = dimension of the polynomials of degree <= j killed by all
functionals of rows of order >= j. A stage of order H is counted as possible if f = u_H - 2u_{H-1} + u_{H-2} >= 0, and then has f parameters.
first part : X1(K,w)  = seed + 1 + stages until u_K = w; then w marks of order K+1 (w(w+1)/2 equations, w new unknowns).
second part: R0(e,w)  = seed + 1 + stages until u_e = w; then a chain of I >= w stages of order e+1 (w + w(w+1)/2 equations).
total = X1 + K + R0, p = K+e+3; with Theorem F one fewer if e <= K-1.   python3 count.py"""
import sys; sys.dont_write_bytecode = True
from functools import lru_cache
SLACK = int(sys.argv[1]) if len(sys.argv) > 1 else 0      # require u_H - 2u_{H-1} >= SLACK
M = {4:4, 6:7, 8:11, 10:15, 11:17, 12:19, 13:22, 14:25, 15:28, 16:34, 17:37, 18:41}
def seed(q, k): return tuple(j if j > q else max(0, 2*j-1-q) for j in range(k+1))
def options(q, k, maxst):
    """dict (stages, w) -> largest number of parameters"""
    start = {seed(q, k): 0}; out = {}; layer = start
    for n in range(maxst+1):
        for u, f in layer.items(): out[n, u[k]] = max(out.get((n, u[k]), -99), f)
        new = {}
        for u, f in layer.items():
            for H in range(2, k+1):
                if u[H] == 0: continue
                p = u[H] - 2*u[H-1] + u[H-2]
                if u[H] - 2*u[H-1] < SLACK: continue
                if p < 0: continue
                v = list(u)
                for j in range(H+1): v[j] = max(0, v[j]-1)
                for j in range(1, k+1): v[j] = max(v[j], v[j-1])
                v = tuple(v)
                if new.get(v, -1) < f+p: new[v] = f+p
        layer = new
        if len(layer) > 20000: layer = dict(sorted(layer.items(), key=lambda t: sum(t[0]))[:20000])
    return out
def tab(k, first, extra=0):
    """best (total stages, w, q, surplus) lists"""
    res = []
    for q in M:
        if q < (k+1 if first else max(2, k-3)) and first: continue
        if q < k-3 or q > 2*k: continue
        for (n, w), f in options(q, k, 16).items():
            if w == 0: continue
            if first:
                if w > (k-2)//2: continue
                s = f + w - w*(w+1)//2
                if s < 0: continue
            else: s = f - w - w*(w+1)//2
            res.append((M[q]+1+n, w, q, s))
    return res
if __name__ == '__main__':
    X = {}; R = {}
    for K in range(6, 14):
        t = tab(K, True); m = min(a[0] for a in t); X[K] = sorted((a for a in t if a[0] <= m+1), key=lambda a: (a[0], -a[3])); print("first  K", K, "max w", (K-2)//2, "(X1, w, q, surplus):", X[K][:5])
    for e in range(5, 14):
        t = tab(e, False); best = {}
        for a in t:
            if a[0] not in best or a[3] > best[a[0]][3]: best[a[0]] = a
        m = [best[k] for k in sorted(best) if best[k][3] >= -(e+6)][:4]; R[e] = m; print("second e", e, "(R0, w, q, params - equations, marks and chain not counted):", m)
    print("\n p  (K,e): total without F, with the number of free unknowns left (chain nodes, d, marks: at most K+2 - 1)")
    for p in range(15, 29):
        L = []
        for K in X:
            e = p-3-K
            if e not in R or e > K+1: continue
            for x in X[K][:1]:
                for r in R[e]:
                    free = r[3] + K + 1 + min(0, x[3]-(x[1]+1)+0) + 1
                    if free >= 0: L.append((x[0]+K+r[0] - (1 if e <= K-1 else 0), "K%d e%d X1=%d R0=%d w=%d q=%d,%d surplus %d %s" % (K, e, x[0], r[0], r[1], x[2], r[2], free, "F" if e <= K-1 else "")))
        L.sort(); print(p, L[:4])
