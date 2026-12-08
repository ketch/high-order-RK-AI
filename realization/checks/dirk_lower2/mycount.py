"""Own enumeration for Theorem 1 of dirk/lower2/NOTES.md, written from the statements of (a)-(e) and
Lemmas 4, 5, 6 before count.py of the notes was read.  Exhaustive search over all states.

Events (one per stage of order >= k):
  a-stage: new (kappa+1) or old;      other stage, type b (order k+1) or c (order >= k+2):
  'new' (Z and W grow), 'down' (only W grows, kappa-1), 'idle' (neither; only possible if X_k != 0, fact (c)).
State: a used, b used, kappa, X (True if X_k(s) = 0), ex = new c-stages since the last a-, b- or down stage
(exact block), bl = new stages that are not a-stages since the last a- or down stage, hasb = a b-stage in this
interval, nonA = dim V_(k+1)(s) (only followed while X_k = 0), over = U_k = 0 has been reached.
The search returns the largest number of new stages after each state.
usage: python3 mycount.py
"""
import functools, sys
sys.setrecursionlimit(100000)

def maxnew(g=2, h=2, lemma5=3, lemma6=4, xrule=True, k0rule=True, first=None, second0=False):
    """lemma5 / lemma6: the bound on dim V_(k+1)(s) / dim V_k(s); None = rule not used.
    xrule: 'dim Q <= 2 kappa if X_k = 0' and (c).  first: 'old', 'new' or None (kind of the first a-stage).
    second0: the second a-stage only while kappa = 0 (that is, new, down, new)."""
    @functools.lru_cache(maxsize=None)
    def best(a, b, kap, X, ex, bl, hasb, nonA):
        res = (0, '')
        def upd(gain, name, st):
            nonlocal res
            v, t = best(*st) if st else (0, '')
            if v+gain > res[0]: res = (v+gain, name+' '+t)
        # a-stages
        if a < g and not (second0 and a == 1 and kap > 0):
            if not (a == 0 and first == 'old'):
                upd(1, 'A', (a+1, b, kap+1, X, 0, 0, False, nonA))
            if not (a == 0 and first == 'new'):
                upd(0, 'a', (a+1, b, kap, False, 0, 0, False, 0))
        if a == 0: return res                                     # fact (a)
        for typ in 'bc':
            if typ == 'b' and b == h: continue
            if typ == 'c' and b == 0: continue                    # fact (b)
            nb = b+(typ == 'b')
            # regular new
            ok = True
            nA = nonA+1 if X else 0
            if X and lemma5 is not None and nb == 1 and nA > lemma5: ok = False
            if X and lemma6 is not None and a == 1 and nA+1 > lemma6: ok = False
            nex = ex+1 if typ == 'c' else 0
            if nex > (2*kap if (X and xrule) else 2*kap+1): ok = False
            nh = hasb or typ == 'b'
            nbl = bl+1
            end = False
            if kap == 0 and k0rule:
                if nbl > (2 if nh else 1): ok = False
                end = nbl == 2                                    # then U_k = 0: no further new stage
            if ok:
                if end: upd(1, typ.upper()+'(end)', None)
                else: upd(1, typ.upper(), (a, nb, kap, X, nex, min(nbl, 2) if kap == 0 else 0, nh if kap == 0 else False, nA))
            # down; kappa >= 0 while U_k != 0 (fact (e))
            if kap >= 1:
                upd(0, 'down'+typ, (a, nb, kap-1, False, 0, 0, False, 0))
            # idle
            if typ == 'b' and (not X or not xrule):
                upd(0, 'idleb', (a, nb, kap, X, 0, bl, True if kap == 0 else False, nonA))
        return res
    return best(0, 0, 0, True, 0, 0, False, 0)

if __name__ == '__main__':
    print('A: new a-stage, a: old a-stage, B/C: new b-/c-stage')
    print('Theorem 1, all rules              ', maxnew())
    print('first a-stage new                 ', maxnew(first='new'))
    # in a window only (a), (b), (e), Lemma 4 without the X_k = 0 part may be used
    w = maxnew(first='old', lemma5=None, lemma6=None, xrule=False)
    print('first a-stage old, window rules   ', w)
    print('new, down, then second a-stage    ', maxnew(first='new', second0=True))
    print('controls:')
    print('  without Lemma 6                 ', maxnew(lemma6=None))
    print('  without Lemma 5                 ', maxnew(lemma5=None))
    print('  without Lemma 4 (ii)            ', maxnew(k0rule=False))
    print('  window rules without Lemma 4(ii)', maxnew(first='old', lemma5=None, lemma6=None, xrule=False, k0rule=False))
    print('  Lemma 4 only                    ', maxnew(lemma5=None, lemma6=None, xrule=False))
    print('  explicit rules (Lemma 5: 2, Lemma 6: 3), [S2] has 13', maxnew(lemma5=2, lemma6=3))
    print('N(g,h), all rules:', {(g, h): maxnew(g, h)[0] for g in (2, 3) for h in (2, 3, 4, 5)})
    print('the same with the explicit rules ([S2]: 13, 18, 23, 28 and 25 for (3,2)):', {gh: maxnew(*gh, lemma5=2, lemma6=3)[0] for gh in ((2, 2), (2, 3), (2, 4), (2, 5), (3, 2))})
