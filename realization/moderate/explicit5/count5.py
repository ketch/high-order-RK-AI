"""Counts [H] for both parts from all seeds (NOTES.md, Section 2).
State: u_j = dim U(j). A stage of order H has u_H - 2 u_(H-1) + u_(H-2) parameters (0 is allowed only if u_(H-2) = 0 and u_(H-1) >= 4, see pencil.jl) and lowers u_j by one for j <= H.
First part: w = u_K before the marks, w <= (K-2)/2 and w <= K-q/2 (Section 4); w(w+1)/2 - w - l(l+1)/2 equations, l = u_(K-1) before the marks; quadratic conditions for rows of order 2v and 2v+1.
Second part: w = u_e before the chain, w + w(w+1)/2 - l(l+1)/2 equations, 2 + I further unknowns."""
import sys
from functools import lru_cache
SEED = {10: (15, 5, 1, 0), 12: (19, 5, 1, 1), 13: (22, 5, 1, 1), 14: (25, 6, 2, 0), 15: (28, 7, 2, 1), 16: (31, 7, 2, 1)}   # stages, v, profiles at h^v, new ones at h^(v+1)
def start(q, k): return tuple(max(0, 2*j-1-q) if 2*j > q else 0 for j in range(k+1))
def sequences(q, k, quad, nmax):
    """(number of stages, u_k, u_(k-1)) -> best (parameters - quadratic conditions, orders)"""
    best = {}; layer = {(start(q, k), 0): (0, ())}
    for n in range(nmax+1):
        for (u, H0), (s, o) in layer.items():
            key = (n, u[k], u[k-1])
            if key not in best or best[key][0] < s: best[key] = (s, o)
        new = {}
        for (u, H0), (s, o) in layer.items():
            for H in range(max(H0, 2), k+1):
                if u[H] == 0: continue
                f = u[H]-2*u[H-1]+u[H-2]
                if u[H-1] > 0 and (f < 0 or (f == 0 and (u[H-1] < 4 or u[H-2] > 0))): continue
                c = quad(H); z = (tuple(max(0, x-1) if j <= H else x for j, x in enumerate(u)), H); t = (s+f-c, o+(H,))
                if c > 900: continue
                if z not in new or new[z][0] < t[0]: new[z] = t
        layer = new
    return best
def short(o): return " ".join("%d^%d" % (H, o.count(H)) for H in sorted(set(o)))
def main(first=True):
    print("first parts: K, X1, seed, w, l, surplus (quadratic conditions subtracted), orders")
    for K in range(10, 16):
        L = []
        for q, (M, v, a, b) in SEED.items():
            if q < K+1: continue
            def quad(H): return 0 if H < 2*v else a*(a+1)//2 if H == 2*v else a*(a+1)//2+a*b if H == 2*v+1 else 999
            for (n, w, l), (s, o) in sequences(q, K, quad, 27).items():
                if w < 1 or 2*w > K-2 or 2*w > 2*K-q or l > w: continue
                t = s-(w*(w+1)//2-w-l*(l+1)//2)
                if t >= 0: L.append((M+1+n, -t, q, w, l, sum(quad(H) for H in o), short(o)))
        L.sort()
        if not L: print("  none"); continue
        m = L[0][0]
        for x in [x for x in L if x[0] <= m+1][:5]: print("  K %d X1 %d  q %d w %d l %d surplus %d (quad %d)  %s" % (K, x[0], x[2], x[3], x[4], -x[1], x[5], x[6]))
    print("second parts: e, R0")
    for e, I in ((9, 6), (10, 6), (11, 6), (12, 7), (13, 8), (14, 8), (15, 8)):
        L = []
        for q, (M, v, a, b) in SEED.items():
            for (n, w, l), (s, o) in sequences(q, e, lambda H: 0, 28).items():
                if w < 1 or w > I or l > w: continue
                t = s-(w+w*(w+1)//2-l*(l+1)//2)+2+I
                if t >= 0: L.append((M+1+n, -t, q, w, l, short(o), e+1-w-(w+1)))
        L.sort()
        if not L: print("  none"); continue
        m = L[0][0]
        for x in [x for x in L if x[0] <= m+1][:5]: print("  e %d I %d R0 %d  q %d w %d l %d surplus %d  dim A(e)-(w+1) %d  %s" % (e, I, x[0], x[2], x[3], x[4], -x[1], x[6], x[5]))
if __name__ == "__main__": main()
