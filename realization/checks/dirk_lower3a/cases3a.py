"""cases3a.py: all sequences of events with growth 2, 2 at an end of type O, from the statements of the lemmas only (own program, imports nothing).
k = number of new stages.  Events: stage of order exactly k ('a'), exactly k+1 ('b'), >= k+2 ('c'); new / old / down / idle;
a new b-stage is explicit or implicit; a new c-stage is explicit (Lemma 1); down and idle stages may be implicit (no rule distinguishes this).
State: na, nb used; X (a row acts as 0); b = dim U_(k+1)-dim U_k; rows (while X = 0); block = new stages since the last a-, b- or down stage;
run1 = new stages since b = 1 began or since the last a-stage (b = 1);  cap = upper bound for the number of new stages still to come;
cap4 = the same bound if no new stage is implicit from some state on ((G2): 4).
Options: LAST: the last b-stage comes after the last a-stage (pivots of F_(k+1), F_(k+2); CHECK.md, Section 2).  L3, L4: bounds of Lemmas 3, 4.
L6: rows with both a, both b.  EX: (8 rows, x = 3) excluded.  A four-row state a,b,c,c followed by a down stage has W = 0."""
import sys
from functools import lru_cache
sys.setrecursionlimit(100000)
INF = 99
def run(LAST=True, L3=3, L4=5, L6=8, EX=True, G2=True, FOUR=True, L5=5):
    def rowcap(na, nb):
        if na == 0: return 0
        if nb == 0: return na
        if nb == 1: return na+3
        return L5 if na == 1 else L6
    @lru_cache(None)
    def best(na, nb, X, b, rows, block, run1, cap, cap4):
        """(largest number of further new stages, one sequence of events)"""
        # bounds that hold in this state
        if X and b == 2 and na == 2:
            if nb == 2: cap = min(cap, L3)
            if nb == 1: cap = min(cap, L4)
            if G2: cap4 = min(cap4, 4)
        res = (0, ())                                   # W may be 0 here: the sequence may stop at any time
        if cap <= 0: return res
        def go(name, gain, st):
            nonlocal res
            v, s = best(*st)
            if v+gain > res[0]: res = (v+gain, (name,)+s)
        # a-stage
        if na < 2 and not (LAST and nb == 2):
            if not X:
                if rows+1 <= rowcap(na+1, nb): go('a new', 1, (na+1, nb, 0, b+1, rows+1, 0, 0, cap, cap4))
                go('a old*', 0, (na+1, nb, 1, b, rows, 0, 0, cap, cap4))
            else:
                go('a new', 1, (na+1, nb, 1, b+1, rows, 0, 0, cap-1, cap4))
                go('a old', 0, (na+1, nb, 1, b, rows, 0, 0, cap, cap4))
        if na == 0: return res                          # the first stage is an a-stage
        for kind in 'bc':
            if kind == 'b' and nb == 2: continue
            if kind == 'c' and nb == 0: continue        # the first stage of order > k is a b-stage
            nb2 = nb+(kind == 'b')
            if LAST and kind == 'b' and nb2 == 2 and na < 2: continue
            # new
            for impl in ((0, 1) if kind == 'b' else (0,)):
                if not X:
                    if rows+1 > rowcap(na, nb2): continue
                    if kind == 'c' and block+1 > 2*(b-1): continue
                    go(kind+' new'+(' impl' if impl else ''), 1, (na, nb2, 0, b, rows+1, block+1 if kind == 'c' else 0, 0, cap, cap4))
                else:
                    c4 = INF if impl else cap4-1
                    if not impl and cap4 <= 0: continue
                    if kind == 'c' and block+1 > 2*(b-1)+1: continue
                    if b == 1:                           # one new stage, or two if the second one kills W
                        if run1 == 1:
                            if 1 > res[0]: res = (1, (kind+' new, W = 0',))
                            continue
                        go(kind+' new'+(' impl' if impl else ''), 1, (na, nb2, 1, b, rows, block+1 if kind == 'c' else 0, 1, cap-1, c4))
                    else: go(kind+' new'+(' impl' if impl else ''), 1, (na, nb2, 1, b, rows, block+1 if kind == 'c' else 0, 0, cap-1, c4))
            # down: only if b >= 2 (b >= 1 afterwards, W != 0)
            if b >= 2:
                cc = cap
                if not X:
                    if EX and (na, nb2, rows) == (2, 2, 8) and kind == 'c': cc = min(cc, 2)
                    if FOUR and (na, nb, rows) == (1, 1, 4): cc = 0
                go(kind+' down'+('' if X else '*'), 0, (na, nb2, 1, b-1, rows, 0, 0, cc, cap4))
            # idle: only if X; a b-stage that is idle still ends the exact block
            if X and kind == 'b': go('b idle', 0, (na, nb2, 1, b, rows, 0, run1, cap, cap4))
        return res
    # implicit new stage: (G2) cannot be applied to states before it; cap4 is reset to INF and starts again at the next state
    v = best(0, 0, 0, 1, 0, 0, 0, INF, INF)
    firsts = {}
    # largest k for each situation at s_X: go through prefixes with X = 0
    seen = set()
    def walk(na, nb, b, rows, block):
        if (na, nb, b, rows, block) in seen: return
        seen.add((na, nb, b, rows, block))
        def rec(name, st):
            w = best(*st); key = (na, nb, name); val = rows+w[0]
            if val > firsts.get(key, (-1,))[0]: firsts[key] = (val, rows, w[1])
        if na < 2 and not (LAST and nb == 2):
            rec('old a', (na+1, nb, 1, b, rows, 0, 0, INF, INF))
            if rows+1 <= rowcap(na+1, nb): walk(na+1, nb, b+1, rows+1, 0)
        if na == 0: return
        for kind in 'bc':
            if (kind == 'b' and nb == 2) or (kind == 'c' and nb == 0): continue
            nb2 = nb+(kind == 'b')
            if LAST and kind == 'b' and nb2 == 2 and na < 2: continue
            if rows+1 <= rowcap(na, nb2) and not (kind == 'c' and block+1 > 2*(b-1)): walk(na, nb2, b, rows+1, block+1 if kind == 'c' else 0)
            if b >= 2:
                cc = INF
                if EX and (na, nb2, rows) == (2, 2, 8) and kind == 'c': cc = 2
                if FOUR and (na, nb, rows) == (1, 1, 4): cc = 0
                rec('down '+kind, (na, nb2, 1, b-1, rows, 0, 0, cc, INF))
    walk(0, 0, 1, 0, 0)
    return v, firsts
if __name__ == '__main__':
    for name, opt in (('statements of the notes', dict(LAST=False)), ('and: last b-stage after last a-stage', dict(LAST=True)), ('the same without (G2)', dict(LAST=True, G2=False))):
        v, f = run(**opt)
        print('== %s: largest k = %d\n   e.g. %s' % (name, v[0], ', '.join(v[1])))
        for key in sorted(f, key=lambda z: (-f[z][0], z)): print('   a used %d, b used %d, s_X = %-7s rows %d  k <= %d   then: %s' % (key[0], key[1], key[2]+',', f[key][1], f[key][0], ', '.join(f[key][2])))
    print('== controls (largest k), with LAST:')
    for name, opt in (('Lemma 4 with 6', dict(L4=6)), ('Lemma 4 with 4', dict(L4=4)), ('Lemma 3 with 4', dict(L3=4)), ('Lemma 6 with 9 rows', dict(L6=9)), ('(8,3) not excluded', dict(EX=False)), ('four rows then down allowed', dict(FOUR=False)), ('only the rules of lower2', dict(L3=INF, L4=INF, L6=INF, EX=False, FOUR=False, G2=False, L5=4)), ('the same, LAST=False', dict(LAST=False, L3=INF, L4=INF, L6=INF, EX=False, FOUR=False, G2=False, L5=4))):
        print('   %-32s %d' % (name, run(**opt)[0][0]))
