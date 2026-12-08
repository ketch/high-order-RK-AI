"""count.py: the count in the proof of Theorem 1 of NOTES.md, in two ways, and the stage bounds that follow.   python3 count.py"""
from functools import lru_cache
from itertools import product
import sys
sys.setrecursionlimit(10000)
# ---- first way: recursion over the events.  g = h = 2.
# X: are there rows that act as 0; kap; fl, bl: a-stages and b-stages left; v: rows of V_(k+1) so far (used only while X = 0);
# blk: new stages since the last a-, b- or down stage; z: new stages since the last a- or down stage (used for kap = 0)
@lru_cache(None)
def best(X, kap, fl, bl, v, blk, z):
    r = 0; used = 2-bl
    if fl: r = max(r, 1+best(X, kap+1, fl-1, bl, v, 0, 0), best(1, kap, fl-1, bl, 0, 0, 0))            # a-stage, new or old
    def vmax():                                                                                         # X = 0: how many rows of V_(k+1) are allowed
        m = 99
        if fl == 1: m = min(m, 3)          # Lemma 6: one a-stage so far, at most 4 rows in V_k
        if used == 1: m = min(m, 3)        # Lemma 5
        return m
    started = fl < 2                                                                                    # V_k = 0 before the first a-stage
    if bl and started:                                                                                  # b-stage
        if kap == 0:
            if X: r = max(r, 1)                                                                         #   new and the last one (U becomes 0)
            if X and z == 0: r = max(r, 1+best(X, 0, fl, bl-1, 0, 0, 1))
            if X: r = max(r, best(X, 0, fl, bl-1, 0, 0, z))
        else:
            mm = 3 if (fl == 1 or used+1 == 1) else 99
            if X or v+1 <= mm: r = max(r, 1+best(X, kap, fl, bl-1, 0 if X else v+1, 0, z+1))
            if X: r = max(r, best(X, kap, fl, bl-1, 0, 0, z))                                           #   neither rank grows: only if X != 0
            r = max(r, best(1, kap-1, fl, bl-1, 0, 0, 0))                                               #   down
    if used:                                                                                            # c-stage (the first row of V_(k+1) is a b-stage)
        if kap == 0:
            if blk == 0: r = max(r, 1)
            if blk == 0 and z == 0: r = max(r, 1+best(X, 0, fl, bl, 0, 1, 1))
        else:
            if blk < (2*kap+1 if X else 2*kap) and (X or v+1 <= vmax()): r = max(r, 1+best(X, kap, fl, bl, 0 if X else v+1, blk+1, z+1))
            r = max(r, best(1, kap-1, fl, bl, 0, 0, 0))
    return r
# ---- second way: closed blocks, all arrangements of the events (independent of the recursion)
def brute(first_old):
    """strings over A a (a-stage new, old), B b d (b-stage new, old, down), D (c-stage down), n (c-stage new)"""
    mx = [0, '']
    def rec(s, X, kap, na, nb, rowsV, inblk, zblk, N, ended):
        if N > mx[0]: mx[0], mx[1] = N, s
        if ended: return
        if na < 2:
            if not (first_old and na == 0): rec(s+'A', X, kap+1, na+1, nb, rowsV, 0, 0, N+1, False)
            rec(s+'a', True, kap, na+1, nb, rowsV, 0, 0, N, False)
        if na == 0: return
        for ev in 'BbdDn':
            isb = ev in 'Bbd'
            if isb and nb == 2: continue
            if not isb and nb == 0: continue
            if ev == 'b' and not X: continue
            if ev in 'dD':
                if kap == 0: continue
                rec(s+ev, True, kap-1, na, nb+isb, 0, 0, 0, N, False); continue
            if ev == 'b': rec(s+ev, X, kap, na, nb+1, 0, 0, zblk, N, False); continue
            nb2 = nb+isb; rv = rowsV+1
            if not X:
                if na == 1 and 1+rv > 4: continue
                if nb2 == 1 and rv > 3: continue
            cur = 0 if isb else inblk+1
            if not isb and cur > ((2*kap+1) if X and kap > 0 else 2*kap if kap > 0 else 1): continue
            if kap == 0:
                rec(s+ev+'.', X, 0, na, nb2, 0, cur, zblk+1, N+1, True)
                if zblk == 0: rec(s+ev, X, 0, na, nb2, 0, cur, 1, N+1, False)
            else: rec(s+ev, X, kap, na, nb2, 0 if X else rv, cur, zblk+1, N+1, False)
    rec('', False, 0, 0, 0, 0, 0, 0, 0, False); return mx
if __name__ == '__main__':
    n1 = best(0, 0, 2, 2, 0, 0, 0); n2 = best(1, 0, 1, 2, 0, 0, 0); b1 = brute(False); b2 = brute(True)
    print('largest number of new stages, g = h = 2:            recursion %d, enumeration %d, for example %s' % (n1, b1[0], b1[1]))
    print('the same if the first a-stage acts as 0 (a window):  recursion %d, enumeration %d, for example %s' % (n2, b2[0], b2[1]))
    assert n1 == b1[0] and n2 == b2[0]
    INF = 10**9
    def dims(typ, q, thmA=True, d10=False):
        """least values of d_6..d_q. typ O: d_6 >= 5; typ N: d_6 >= 7 (Theorem 2).  Growth >= 2; (g_k,g_(k+1)) != (2,2) for k >= 15 (O), 14 (N); FINDINGS 50 for DIRK: j+1 <= D^2+3D+1"""
        k0 = 15 if typ == 'O' else 14; d6 = 5 if typ == 'O' else 7
        out = {5: d6-2, 6: d6}; cur = {g: d6+g for g in range(2, 40)}; out[7] = d6+2
        for k in range(6, q-1):
            new = {}
            for g, d in cur.items():
                for h in range(2, 40):
                    if thmA and k >= k0 and g+h < 5: continue
                    if k+1 > (g+h)**2+3*(g+h)+1 and not (typ == 'N' and k+2 == q): continue      # item 50 needs unique polynomials in E_(k+2)
                    e = d+h
                    if d10 and typ == 'O' and k+2 == 10: e = max(e, 14)
                    new[h] = min(new.get(h, INF), e)
            cur = new; out[k+2] = min(cur.values())
        return out
    def bound(p, **kw):
        q = p//2; O = dims('O', q, **kw); N = dims('N', q, **kw)
        if p % 2: r = {'OO': q+1+2*O[q]+1, 'ON': q+1+O[q]+N[q], 'NN': q+1+2*N[q]}
        else: r = {'OO': q+1+O[q]+O[q-1], 'ON': q+1+O[q]+N[q-1], 'NN': q+N[q]+N[q-1]}
        return r
    known = {12: 15, 13: 18, 14: 20, 15: 23, 16: 26, 17: 29, 18: 32, 19: 36, 20: 39, 21: 43, 22: 47}
    print('  p  FINDINGS 58  |  both ends O, one end O, no end O | bound | if also d_10 >= 14 at every end of type O | best method')
    for p in list(range(12, 51))+[60, 61, 62, 80, 100]:
        old = 5*(p//2)-(12 if p % 2 else 15); r = bound(p); b = min(r.values()); c = min(bound(p, d10=True).values())
        prev = min(bound(p, thmA=False).values())
        if p in known: assert b <= known[p] and c <= known[p]
        print('%4d %6d (%d with item 50) | %4d %4d %4d | %4d%s | %4d%s | %s' % (p, old, prev, r['OO'], r['ON'], r['NN'], b, ' *' if b > prev else '  ', c, ' *' if c > b else '  ', known.get(p, '')))
