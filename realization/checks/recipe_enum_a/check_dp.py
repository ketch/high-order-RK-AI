"""Checker A for realization/recipe_enum (2026-12-11). Independent tests of the dynamic programs of recipes.py.
1. Second parts after open15: recipes.second_parts (DP over states) against an exhaustive enumeration written here
   (count13.py's recursion, rules copied from count13.py and NOTES Sec. 1), with the prefix exclusion 8,9,9,10,10.
2. First parts: recipes.first_sequences (DP) against an exhaustive enumeration written here (count5.py's rules).
3. Both-built minima per order, with the recipe that attains them (all recipes, not only those kept in the log).
python3 check_dp.py   (run in a folder that holds recipes.py)"""
import sys, time
sys.setrecursionlimit(10000)
import recipes as R

def lower(u, j): return tuple(max(0, x-1) if i <= j else x for i, x in enumerate(u))

# ---------- 1. second parts, open15 ----------
def brute_second(e, nmax):
    """exhaustive: all sequences after open15 with <= nmax stages; best (s - tr) per (n, w, l)"""
    u0 = tuple([0]*7+[2, 5, 8]+list(range(10, e+3)))
    best = {}
    def rec(u, o, s, tr):
        n = len(o)
        if u[e-2] == 0 and u[e-1] <= 1 and u[e] >= 1:
            k = (n, u[e], u[e-1])
            if k not in best or best[k] < s-tr: best[k] = s-tr
        if n == nmax: return
        lo = o[-1] if o else 8; hi = min(e, o[-1]+1) if o else 8
        for j in range(lo, hi+1):
            if u[j] == 0: continue
            p = u[j]-2*u[j-1]+u[j-2]; new = bool(o) and j > o[-1]
            if p < 0: continue
            if new and p == 0 and (u[j-2] > 2 or (u[j-2] == 2 and not 12 <= j < e)): continue
            o2 = o+(j,)
            if o2[:5] == (8, 9, 9, 10, 10): continue
            rec(lower(u, j), o2, s+p, tr+(1 if new and u[j-2] == 1 else 0))
    rec(u0, (), 0, 0)
    return best

def test_second():
    bad = 0
    for e, nmax in ((9, 12), (10, 16), (11, 18), (12, 22), (13, 25), (14, 28)):
        t0 = time.time(); B = brute_second(e, nmax); D = R.second_parts("open15", e, nmax)
        keys = set(B) | set(D)
        nd = sum(1 for k in keys if B.get(k) != (D[k][0] if k in D else None))
        bad += nd
        print("second parts open15 e=%d n<=%d: %d keys, %d disagreements (%.1f s)" % (e, nmax, len(keys), nd, time.time()-t0), flush=True)
        for k in sorted(keys):
            if B.get(k) != (D[k][0] if k in D else None): print("   ", k, B.get(k), D.get(k, (None,))[0])
    return bad

# ---------- 2. first parts ----------
def brute_first(q, K, quad, nmax, pencil):
    u0 = R.start_seed(q, K); best = {}
    def rec(u, H0, n, s):
        k = (n, u[K], u[K-1])
        if k not in best or best[k] < s: best[k] = s
        if n == nmax: return
        for H in range(max(H0, 2), K+1):
            if u[H] == 0: continue
            f = u[H]-2*u[H-1]+u[H-2]
            if u[H-1] > 0 and f < 0: continue
            if u[H-1] > 0 and f == 0 and (not pencil or u[H-1] < 4 or u[H-2] > 0): continue
            c = quad(H)
            if c > 900: continue
            rec(lower(u, H), H, n+1, s+f-c)
    rec(u0, 0, 0, 0)
    return best

def test_first():
    bad = 0
    for name, q, M, v, a, b, src in R.SEEDS:
        def quad(H): return 0 if H < 2*v else a*(a+1)//2 if H == 2*v else a*(a+1)//2+a*b if H == 2*v+1 else 999
        for K in range(max(7, q-6), q):
            nmax = {7: 14, 8: 14, 9: 14, 10: 14, 11: 14, 12: 15, 13: 15, 14: 15, 15: 15, 16: 14}[K]
            for pen in (False, True):
                t0 = time.time(); B = brute_first(q, K, quad, nmax, pen); D = R.first_sequences(q, K, quad, nmax, pen)
                keys = set(B) | set(D)
                nd = sum(1 for k in keys if B.get(k) != (D[k][0] if k in D else None))
                bad += nd
                if nd or time.time()-t0 > 5: print("first parts %s K=%d n<=%d pencil=%s: %d keys, %d disagreements (%.1f s)" % (name, K, nmax, pen, len(keys), nd, time.time()-t0), flush=True)
    print("first parts: total disagreements %d" % bad, flush=True)
    return bad

# ---------- 3. both-built minima ----------
def both_built():
    FP = {K: R.first_parts(K, 40 if K >= 15 else 32) for K in range(7, 17)}
    SP = {e: R.all_second(e, 4*e) for e in range(8, 18)}
    for p in range(18, 33):
        best = None
        for K in range(7, 17):
            e = p-3-K
            if e < 8 or e > K+1: continue
            for x, w0, nm in R.BUILT1.get(K, []):
                surp = [f["surplus"] for f in FP[K] if f["X1"] == x and f["w1"] == w0 and f["bounds_ok"]]
                fs = max(surp) if surp else 0
                I = K-w0
                for s in SP[e]:
                    w, l = s["w2"], s["l2"]
                    if w > I-1 or 2*w > K+1: continue
                    b2 = R.BUILT2.get((s["opening"], e, s["R0"], w, l))
                    if not b2: continue
                    S = s["params"]+2+I-R.chain(w, l); vis = S-s["triples"]-1
                    if vis < 0 and vis+min(fs, w0) < 0: continue
                    t = x+K+s["R0"]
                    if best is None or t < best[0]: best = (t, K, e, I, x, w0, nm, fs, s["opening"], s["word"], s["R0"], w, l, vis, b2)
        print("order %d record %s both-built %s" % (p, R.RECORD.get(p), best), flush=True)

if __name__ == "__main__":
    b1 = test_second(); b2 = test_first(); both_built()
    print("DONE: disagreements second %d first %d" % (b1, b2))
