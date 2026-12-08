"""count2b.py: the largest number of new stages allowed by the rules (R1)-(R6) of CHECK.md, Section 3.   python3 count2b.py [GMAX]
Written from the statement in CHECK.md; no code from ../dirk_lower2 or ../../dirk/lower2 is used.
Two independent methods:
  walk(g,h,...)  longest path, one stage at a time (g, h arbitrary)
  skel(g,h,...)  all orders of the separating events, each interval between two of them filled as far as the rules allow (small g, h)
Both are compared with the closed forms
  N_old(g,h) = 2gh + 2(g-1)^2 + g - 2       first a-stage acts as 0
  N_gen(g,h) = 2gh + 2g^2 - 2g + h          general case, with at most four rows of V_k while there is one a-stage
"""
import sys
from functools import lru_cache
sys.setrecursionlimit(100000)

def walk(g, h, first_old=False, lem5=True, lem6=True):
    """state: X (0/1), kap, i = a-stages used, j = b-stages used, v = rows of V_(k+1) (only for X = 0, capped at 4),
    e = new stages in the present exact interval, w = new stages since the last a- or down stage (only for kap = 0, capped at 2)"""
    @lru_cache(None)
    def f(X, kap, i, j, v, e, w):
        best = 0
        def upd(x):
            nonlocal best
            if x > best: best = x
        if i < g:
            if not (first_old and i == 0): upd(1+f(X, kap+1, i+1, j, v, 0, 0))     # (R1) new a-stage
            upd(f(1, kap, i+1, j, 0, 0, 0))                                         # (R1) old a-stage
        if i == 0: return best                                                      # (R0)
        for isb in (True, False):
            if isb and j == h: continue
            if not isb and j == 0: continue                                         # (R2) the first row of V_(k+1) ends at a b-stage
            j2 = j+isb
            if kap >= 1: upd(f(1, kap-1, i, j2, 0, 0, 0))                           # down
            if X and isb: upd(f(X, kap, i, j2, 0, 0, w))                            # b-stage at which nothing grows
            # new
            e2 = 0 if isb else e+1
            if e2 > 2*kap+(1 if X else 0): continue                                 # (R3); for kap = 0 (then X = 1) this is (R4), exact part
            if X == 0:
                v2 = min(v+1, 4)
                if lem5 and j2 == 1 and v2 > 3: continue                            # (R5)
                if lem6 and i == 1 and v2 > 3: continue                             # (R6)
                upd(1+f(0, kap, i, j2, v2, e2, 0))
            elif kap >= 1: upd(1+f(1, kap, i, j2, 0, e2, 0))
            else:
                if w == 0: upd(1+f(1, 0, i, j2, 0, e2, 1))
                if w <= 1: upd(1)                                                   # (R4): the polynomials not yet killed become 0 here; nothing follows
        return best
    return f(0, 0, 0, 0, 0, 0, 0)

def skel(g, h, first_old=False):
    """strings over A,a (a-stage new, old), B,b,d (b-stage new, idle, down), D (c-stage down); after each letter an interval of new c-stages"""
    res = [0, '']
    def rec(s, X, kap, i, j, v, N, w):
        # v: rows of V_(k+1) while X = 0; w: new stages since the last a- or down stage.  Fill the interval after the last letter, in every possible size
        cap = 0
        if j and i: cap = 2*kap+(1 if X else 0)
        if not X and (i == 1 or j == 1): cap = min(cap, 3-v)
        for c in range(cap+1):
            N2 = N+c
            if X and kap == 0 and i:
                if w+c > 2: continue
                if w+c == 2:
                    if N2 > res[0]: res[0], res[1] = N2, s+'(%d)' % c
                    continue                                                         # end
            if N2 > res[0]: res[0], res[1] = N2, s+'(%d)' % c
            v2 = v+c if not X else 0; w2 = w+c
            if i < g:
                if not (first_old and i == 0): rec(s+'(%d)A' % c, X, kap+1, i+1, j, v2, N2+1, 0)
                rec(s+'(%d)a' % c, 1, kap, i+1, j, 0, N2, 0)
            if i == 0: continue
            if j < h:
                if X or not ((i == 1 or j == 0) and v2+1 > 3):
                    if not (X and kap == 0 and w2+1 > 2): rec(s+'(%d)B' % c, X, kap, i, j+1, v2+1 if not X else 0, N2+1, w2+1)
                if X: rec(s+'(%d)b' % c, X, kap, i, j+1, 0, N2, w2)
                if kap: rec(s+'(%d)d' % c, 1, kap-1, i, j+1, 0, N2, 0)
            if j and kap: rec(s+'(%d)D' % c, 1, kap-1, i, j, 0, N2, 0)
    rec('', 0, 0, 0, 0, 0, 0, 0)
    return res

N_old = lambda g, h: 2*g*h+2*(g-1)**2+g-2
N_gen = lambda g, h: 2*g*h+2*g*g-2*g+h

if __name__ == '__main__':
    G = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    for g, h in ((2, 2), (2, 3), (3, 2), (2, 4), (2, 5), (3, 3)):
        a = skel(g, h); b = skel(g, h, True)
        print('g,h = %d,%d   skeletons: general %d  %s | first a-stage old %d  %s' % (g, h, a[0], a[1], b[0], b[1]))
        assert a[0] == walk(g, h) and b[0] == walk(g, h, True)
    print('(2,2) without Lemma 5: %d, without Lemma 6: %d, without both: %d' % (walk(2, 2, lem5=False), walk(2, 2, lem6=False), walk(2, 2, lem5=False, lem6=False)))
    bad = 0
    print('general / first a-stage old; rows g = 2.., columns h = 2..')
    for g in range(2, G+1):
        row = []
        for h in range(2, G+1):
            x, y = walk(g, h), walk(g, h, True)
            row.append('%d/%d' % (x, y)); bad += (x != N_gen(g, h))+(y != N_old(g, h))
        print('g = %d: ' % g+'  '.join(row))
    print('differences from the closed forms:', bad)
