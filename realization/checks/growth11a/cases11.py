"""Enumerates all sequences of events for two alpha, three beta, any number of rho, from the statements only, and returns the largest k.
Events: alpha new / old, beta or rho new / down / without effect.  x is counted as the number of new stages that still follow.
Bounds for rows while X = 0:  one alpha: 3 (Lemma 1);  two alpha, no/one beta: 2+0 / 2+2 (Q2);  two beta: 7 (growth10 Lemma 6);  three beta: 11 (Lemma 3).
After s_X: b = 1 and no alpha in between: at most 1 new stage (Q4);  b = 2 and no alpha left: at most 4 (Lemma 4), at most 2 if no alpha and no beta is left (Lemma 5).
The last beta must come after the last alpha (pivots of F_(k+1), F_(k+2)); option 'free' drops this."""
from functools import lru_cache
import sys
def run(limits, three=11, free=False, nbeta=3, trace=False):
    INF = 99
    @lru_cache(None)
    def after(b, al, be, used1, cap):
        """X != 0.  cap: largest number of new stages still allowed by Lemmas 4, 5;  used1: new stages since b = 1 without alpha"""
        if b == 2 and al == 0: cap = min(cap, limits[0] if be else limits[1])
        best = (0, "")
        def upd(r, s, add):
            nonlocal best
            if r[0]+add > best[0]: best = (r[0]+add, s+" "+r[1])
        if cap == 0: return best
        c1 = cap-1 if cap < INF else INF
        if al:
            upd(after(b+1, al-1, be, 0, c1), "An", 1); upd(after(b, al-1, be, 0, cap), "Ao", 0)
        for k in ("B", "r"):
            if k == "B" and not be: continue
            b2 = be-(k == "B")
            if not free and k == "B" and b2 == 0 and al: continue
            if b > 1 or used1 < 1: upd(after(b, al, b2, used1+(b == 1), c1), k+"n", 1)
            if b > 1: upd(after(b-1, al, b2, 0, cap), k+"d", 0)
            if k == "B": upd(after(b, al, b2, used1, cap), k+"0", 0)
        return best
    lim2 = {0: 2, 1: 4, 2: 7, 3: three}
    table = {}
    @lru_cache(None)
    def rows(na, nb, m):
        """X = 0, m rows so far; returns nothing, fills table[(na, nb, rows before s_X, kind of s_X)]"""
        al, be = 2-na, nbeta-nb; b = 1+na
        def put(kind, r): 
            key = (na, nb, kind); 
            if m+r[0] > table.get(key, (-1,))[0]: table[key] = (m+r[0], m, r[0], r[1])
        if al == 0 and be == 0: put("never", (0, ""))
        if al: put("old alpha", after(b, al-1, be, 0, INF)); 
        if na:
            for k in ("B", "r"):
                if k == "B" and not be or k == "r" and not nb: continue
                if not free and k == "B" and be == 1 and al: continue
                if b > 1: put("down "+k, after(b-1, al, be-(k == "B"), 0, INF))
        def ok(a, bb, mm): return mm <= (3 if a == 1 else lim2[bb]) and (bb > 0 or mm == a) and (a < 1 or bb != 1 or mm-a <= 2)
        if al and ok(na+1, nb, m+1): rows(na+1, nb, m+1)
        if na:
            if be and (free or be > 1 or al == 0) and ok(na, nb+1, m+1): rows(na, nb+1, m+1)
            if nb and ok(na, nb, m+1): rows(na, nb, m+1)
    rows(0, 0, 0)
    return table
for free in (False, True):
    t = run((4, 2), free=free)
    print("last beta after last alpha:" if not free else "without this condition:", " largest k =", max(v[0] for v in t.values()))
    for key, v in sorted(t.items()): print("  alpha, beta before s_X, kind of s_X", key, ": k <=", v[0], "=", v[1], "rows +", v[2], "later;", v[3][:60])
print("control: 12 rows instead of 11:", max(v[0] for v in run((4, 2), 12).values()), "; Lemma 5 not used:", max(v[0] for v in run((4, 4)).values()), "; two beta:", max(v[0] for v in run((4, 2), nbeta=2).values()))
