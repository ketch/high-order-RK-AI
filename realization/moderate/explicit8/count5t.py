"""Counts [H] for FIRST parts as in count5.py of ../explicit5, but stages without parameters are also allowed when a level H begins with u_(H-2) = 1 (triple) or 2 (special nodes; to be examined). Printed: surplus, number of triples (each has a hidden node), stages without parameters. python3 count5t.py"""
from count5 import SEED, start, short
def seqs(q, k, quad, nmax, two):
    best = {}; layer = {(start(q, k), 0): (0, (), 0, ())}
    for n in range(nmax+1):
        for (u, H0), t in layer.items():
            key = (n, u[k], u[k-1])
            if u[k-2] == 0 and (key not in best or best[key][0] < t[0]): best[key] = t
        new = {}
        for (u, H0), (s, o, tr, z0) in layer.items():
            for H in range(max(H0, 2), min(k, (H0 or k)+1)+1):
                if u[H] == 0: continue
                f = u[H]-2*u[H-1]+u[H-2]; nl = H > H0
                if u[H-1] > 0 and f < 0: continue
                if u[H-1] > 0 and f == 0 and u[H-2] == 0 and u[H-1] < 4 and not (z0 and z0[-1] == H): continue
                if u[H-1] > 0 and f == 0 and nl and (u[H-2] > (2 if two else 1) or u[H-2] > 0 and not o): continue
                c = quad(H)
                if c > 900: continue
                z = (tuple(max(0, x-1) if j <= H else x for j, x in enumerate(u)), H); t = (s+f-c, o+(H,), tr+(nl and u[H-2] == 1 and bool(o)), z0+((H,) if f == 0 else ()))
                if z not in new or new[z][0] < t[0]: new[z] = t
        layer = new
    return best
for two in (False, True):
    print("u_(H-2) <=", 2 if two else 1, "at the beginning of a level without parameters")
    for K in range(10, 15):
        L = []
        for q, (M, v, a, b) in SEED.items():
            if q < K+1: continue
            quad = lambda H: 0 if H < 2*v else a*(a+1)//2 if H == 2*v else a*(a+1)//2+a*b if H == 2*v+1 else 999
            for (n, w, l), (s, o, tr, z0) in seqs(q, K, quad, 20, two).items():
                if w < 1 or 2*w > K-2 or 2*w > 2*K-q or l > w: continue
                t = s-(w*(w+1)//2-w-l*(l+1)//2)
                if t-tr >= 0: L.append((M+1+n, -(t-tr), t, q, w, l, tr, sum(quad(H) for H in o), z0, short(o)))
        L.sort(); m = L[0][0] if L else 0
        for x in [x for x in L if x[0] <= m+1][:5]: print("  K %d X1 %d q %d w %d l %d surplus %d visible %d triples %d quad %d without parameters %s  %s" % (K, x[0], x[3], x[4], x[5], x[2], -x[1], x[6], x[7], list(x[8]), x[9]))
