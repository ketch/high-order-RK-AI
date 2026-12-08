"""Own recomputation of the stage bounds, orders 18 to 100.  Imports nothing from the repository.
N(g,h): largest number of new stages with g alpha, h beta, from the statements of superlinear/step_two/NOTES.md:
 kappa = b-1.  alpha new: kappa+1; alpha old: X != 0 from then on.  beta/rho: new, or down (kappa-1, X != 0), or (beta only, X != 0) without effect.
 Nothing before the first alpha; the first non-alpha is a beta; exact block (no alpha, beta, down): at most 2kappa new stages while X = 0, 2kappa+1 otherwise;
 block without alpha and down at kappa = 0: at most 1; X = 0 and one beta: dim R_(k+1) <= 2; X = 0 and one alpha: dim R_k <= 3.
Dimensions: d_5 = start, growth >= 2, d_9 >= 14, N(g,h) >= min(k,p-k), k+1 <= D^2+3D+1 with D = g+h (superlinear/PROOF.md),
 no (2,2) for k >= 9, no (2,3) for k >= K23.   Pairs (k, k+1, k+2) with k+2 <= q (columns) or q-1, q (rows)."""
from functools import lru_cache
import sys
sys.setrecursionlimit(10**6)
@lru_cache(None)
def more(X, ka, al, be, na, nb, w, blk):
    """na, nb: alpha, beta so far (capped at 2); w: rows of R_(k+1) so far while X = 0 (capped at 3); blk: new stages in the present block"""
    r = 0
    if al:
        r = max(r, 1+more(X, ka+1, al-1, be, min(na+1, 2), nb, w, 0), more(1, ka, al-1, be, min(na+1, 2), nb, 0, 0))
    if na == 0: return r
    for kind in ("beta", "rho"):
        if kind == "beta" and not be: continue
        if kind == "rho" and nb == 0: continue
        b2, nb2 = (be-1, min(nb+1, 2)) if kind == "beta" else (be, nb)
        # new
        ok = True
        if ka == 0: ok = blk < 1; blk2 = blk+1
        elif kind == "beta": blk2 = 0
        else: ok = blk < (2*ka+1 if X else 2*ka); blk2 = blk+1
        if not X:
            if nb2 == 1 and w+1 > 2: ok = False
            if na == 1 and 1+w+1 > 3: ok = False
        if ok: r = max(r, 1+more(X, ka, al, b2, na, nb2, 0 if X else min(w+1, 3), blk2))
        if ka > 0: r = max(r, more(1, ka-1, al, b2, na, nb2, 0, 0))
        if X and kind == "beta": r = max(r, more(X, ka, al, b2, na, nb2, 0, blk if ka == 0 else 0))
    return r
N = lru_cache(None)(lambda g, h: more(0, 0, g, h, 0, 0, 0, 0) if g+h <= 12 else 10**9)
def allowed(k, p, g, h, K22, K23):
    if g == 2 and h == 2 and k >= K22: return False
    if g == 2 and h == 3 and k >= K23: return False
    D = g+h
    return min(k, p-k) <= N(g, h) and k+1 <= D*D+3*D+1
def least(p, start, K, K22, K23, GM=16):
    """shortest path over states (k, last growth)"""
    best = {None: start}                                   # d_5
    for k in range(6, K+1):                                # choose growth d_k - d_(k-1)
        new = {}
        for h in range(2, GM):
            v = [d for g, d in best.items() if g is None or allowed(k-2, p, g, h, K22, K23)]
            if not v: continue
            v = [d+h for d in v if not (k == 9 and p >= 18 and d+h < 14)]
            if v: new[h] = min(v)
        best = new
    return min(best.values())
def bound(p, K22, K23):
    q = p//2; assert p >= 18
    col = q+1+least(p, 5, q, K22, K23)
    if p % 2 == 0: return col+least(p, 5, q-1, K22, K23)
    return col+min(1+least(p, 5, q, K22, K23), least(p, 7, q, K22, K23))
if __name__ == "__main__":
    INF = 10**9
    print("N(2,2..5) =", [N(2, h) for h in (2, 3, 4, 5)], " N(3,2) =", N(3, 2))
    g10 = {p: bound(p, 9, INF) for p in range(18, 101)}
    g11 = {p: bound(p, 9, 13) for p in range(18, 101)}
    print("least d_k, k = 9..24, p = 48:", [least(48, 5, k, 9, 13) for k in range(9, 25)])
    print("p: without, with Theorem 1"); print(", ".join(f"{p}: {g10[p]} {g11[p]}" for p in g10))
    print("first order that changes:", min(p for p in g10 if g10[p] != g11[p]))
    # sensitivity: which k of the new rule matter
    for K in (12, 14, 15, 16, 20): print("no (2,3) from k =", K, ":", {p: bound(p, 9, K) for p in (28, 30, 31, 32, 33, 34, 36, 40, 50, 100)})
    import re
    log = open(sys.argv[1]).read() if len(sys.argv) > 1 else ""
    if log:
        line = [l for l in log.splitlines() if l.startswith("order:")][0]
        th = {int(a): (int(b), int(c)) for a, b, c in re.findall(r"(\d+): (\d+) (\d+)", line)}
        print("orders compared with the log of count11.py:", len(th), " all equal:", all(th[p] == (g10[p], g11[p]) for p in g10) and len(th) == 83)
