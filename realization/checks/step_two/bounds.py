"""Stage bounds from N(g,h), own code.   Run: python3 bounds.py
Spaces: columns F_5..F_q (type I); rows F^_5..F^_{q-1} (p = 2q) or F^_5..F^_q (p = 2q+1).  Starting values at degree 5: 5; rows without end column: 6.
g_k = d_{k+1}-d_k >= 2 for 5 <= k <= p-5; a pair (g_k, g_{k+1}) needs min(k, p-k) <= N(g_k, g_{k+1});
and Theorem 1 of superlinear/PROOF.md: 2(k+2) <= p (columns, and rows if h = 0) or <= p-1 (rows): k+1 <= s^2+3s+1, s = g_k+g_{k+1}."""
from count_own import notes, better
G = range(2, 13)
def table(f):
    T = {(g, h): f(g, h) for g in range(2, 7) for h in range(2, 11 - 2*(g - 2)) if h <= 9}
    return lambda g, h: T.get((g, h), 10**9)                                    # pairs not computed are allowed, which can only weaken the bound
def least(p, start, K, N, thm1, lim):
    """least possible dimension at degree K: exhaustive minimization over all sequences g_5..g_{K-1} (dynamic programming on the last growth)"""
    assert 5 <= K <= p - 4
    if K == 5: return start
    cur = {g: start + g for g in G}                                             # degree 6
    for k in range(5, K - 1):                                                   # pair (g_k, g_{k+1}), reaches degree k+2 <= K
        assert k + 1 <= p - 5 and 2*(k + 2) <= lim
        ok = lambda g, h: min(k, p - k) <= N(g, h) and (not thm1 or k + 1 <= (g + h)**2 + 3*(g + h) + 1)
        cur = {h: min(d + h for g, d in cur.items() if ok(g, h)) for h in G}
    return min(cur.values())
def bound(p, N, thm1=True):
    q = p//2; col = least(p, 5, q, N, thm1, p)
    if p % 2 == 0: c = [q + 1 + col + least(p, 5, q - 1, N, thm1, p - 1)]*2     # h = 0 and h != 0 give the same number
    else: c = [q + 1 + col + 1 + least(p, 5, q, N, thm1, p - 1), q + 1 + col + least(p, 6, q, N, thm1, p - 1)]   # end column (always if h = 0) / h != 0 and no end column
    return min(c), c
if __name__ == '__main__':
    inf = lambda g, h: 10**9; only = lambda v: (lambda g, h: v if (g, h) == (2, 2) else 10**9); full = table(notes); imp = table(better)
    assert [full(2, h) for h in range(2, 6)] == [14, 19, 24, 29] and [imp(2, h) for h in range(2, 6)] == [13, 18, 23, 28]
    print('   p  5p/2  +Thm1  only N(2,2)=14  full N | Lemma 3 with 2: only N(2,2)=13  full N')
    dep = []
    for p in range(12, 101):
        old = 5*(p//2) - (11 if p % 2 == 0 else 8); r = [bound(p, f)[0] for f in (inf, only(14), full, only(13), imp)]
        assert bound(p, inf, False)[0] == old
        if p % 2: assert len(set(bound(p, full)[1])) == 1 or p > 33
        if r[1] < r[2]: dep.append(p)
        print(f'{p:4d} {old:5d} {r[0]:6d} {r[1]:15d} {r[2]:7d} | {r[3]:36d} {r[4]:7d}')
    print('orders <= 100 at which the bound of the notes needs more than N(2,2):', dep)
    print('N(2,2) alone also without Theorem 1 of superlinear:', {p: bound(p, only(14), False)[0] for p in (34, 40, 50, 60)})
    from count_own import make
    short = table(make(l3=2, l4=None, l2=False)); print('Short route (Lemma 1, Lemma 3 with 2; no Lemma 2, no Lemma 4): N(2,2..5) =', [short(2, h) for h in range(2, 6)], {p: bound(p, short)[0] for p in (34, 35, 36, 37, 38, 39, 40, 50, 60, 100)})
