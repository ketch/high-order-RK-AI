"""Checker A, part 2: exhaustive enumerations for larger cases than check_dp.py.
Second parts for all openings of recipes.OPENINGS (open15, Ialpha, reflected seeds of orders 12, 14, 16), first parts up to
n = 24 free stages for K = 14, 15, 16.  python3 check_dp2.py"""
import sys, time
import recipes as R
from check_dp import lower, brute_first

def brute_second(op, e, nmax):
    if op == "open15": u0 = tuple([0]*7+[2, 5, 8]+list(range(10, e+3))); starts = (8,); seedrule = False
    elif op == "Ialpha": u0 = tuple([0]*5+[1, 3, 6]+list(range(8, e+3))); starts = (7, 8); seedrule = False
    else:
        q, M = op; u0 = tuple([max(0, 2*j-1-q) if j <= q else j for j in range(e+1)]+[e+1, e+2])
        starts = tuple(H for H in range(2, e+1) if u0[H] > 0); seedrule = True
    best = {}
    def rec(u, o, s, tr):
        n = len(o)
        if u[e-2] == 0 and u[e-1] <= 1 and u[e] >= 1:
            k = (n, u[e], u[e-1])
            if k not in best or best[k] < s-tr: best[k] = s-tr
        if n == nmax: return
        if not o: Js = starts
        elif seedrule: Js = range(o[-1], e+1)
        else: Js = range(o[-1], min(e, o[-1]+1)+1)
        for j in Js:
            if u[j] == 0: continue
            p = u[j]-2*u[j-1]+u[j-2]; new = bool(o) and j > o[-1]
            if p < 0: continue
            if seedrule:
                if u[j-1] > 0 and p == 0 and (u[j-1] < 4 or u[j-2] > 0): continue
            elif new and p == 0 and (u[j-2] > 2 or (u[j-2] == 2 and not 12 <= j < e)): continue
            o2 = o+(j,)
            if op == "open15" and o2[:5] == (8, 9, 9, 10, 10): continue
            if op == "Ialpha" and o2[:4] in ((7, 8, 8, 8), (7, 8, 8, 9)): continue
            rec(lower(u, j), o2, s+p, tr+(1 if new and u[j-2] == 1 and not seedrule else 0))
    rec(u0, (), 0, 0)
    return best

def cmp(B, D):
    keys = set(B) | set(D)
    return keys, [k for k in sorted(keys) if B.get(k) != (D[k][0] if k in D else None)]

if __name__ == "__main__":
    tot = 0
    for op in R.OPENINGS:
        for e in range(8, 18):
            if op == "Ialpha" and e > 11: continue
            nmax = {"open15": 3*e-6, "Ialpha": 3*e-6}.get(op, 2*e-6) if not isinstance(op, tuple) else 2*e-8
            t0 = time.time(); B = brute_second(op, e, nmax)
            if time.time()-t0 > 600: print("slow", op, e); break
            D = R.second_parts(op, e, nmax); keys, bad = cmp(B, D); tot += len(bad)
            print("second %s e=%d n<=%d: %d keys, %d disagreements (%.1f s)" % (R.oname(op), e, nmax, len(keys), len(bad), time.time()-t0), flush=True)
            for k in bad[:10]: print("   ", k, B.get(k), D.get(k, (None,))[0])
            if time.time()-t0 > 120: break
    for name, q, M, v, a, b, src in R.SEEDS:
        if q < 15: continue
        def quad(H): return 0 if H < 2*v else a*(a+1)//2 if H == 2*v else a*(a+1)//2+a*b if H == 2*v+1 else 999
        for K in range(14, q):
            for pen in (False, True):
                t0 = time.time(); B = brute_first(q, K, quad, 24, pen); D = R.first_sequences(q, K, quad, 24, pen)
                keys, bad = cmp(B, D); tot += len(bad)
                print("first %s K=%d n<=24 pencil=%s: %d keys, %d disagreements (%.1f s)" % (name, K, pen, len(keys), len(bad), time.time()-t0), flush=True)
    print("DONE total disagreements %d" % tot)
