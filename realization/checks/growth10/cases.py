"""cases.py: all sequences of events for d_(k+1) = d_k+2, d_(k+2) = d_(k+1)+2, written from the STATEMENTS of the lemmas (not from the table in Section 5).
State: x-decrements so far (new), b, al, be = number of alpha, beta stages so far, zero = (X != 0), and the rows so far by type while X = 0.
Events: alpha new/old, beta or rho new/down/without effect. Result: the largest possible k (= number of new stages when x reaches 0).
Rules: table of effects; (Q1); (Q2) X = 0 and one beta: at most 2 rows of R_(k+1), none without beta; (Q3) X = 0 and one alpha: at most 3 rows,
 and after alpha,beta,rho a state with b = 1 has x = 0; (Q4) with b = 1 at most one new stage until the next alpha, b = 1 and down only if x = 0;
 Lemma 4: b = 2 and no alpha later => x <= 4; Lemma 5: b = 2, no alpha and no beta later => x <= 2; Lemma 6: X = 0, all four used => at most 7 rows.
Option LIMIT (the repaired Lemma 6 of CHECK.md): if X(s-1) = 0 and all four special stages are before s, then R_k(s) has at most LIMIT rows (s included)."""
import sys
from functools import lru_cache
sys.setrecursionlimit(10000)
def largest(lem4=4, lem5=2, lem6=7, limit=99, q3=True, show=False):
    @lru_cache(None)
    def rest(b, al, be, zero, rows, r1, one, f_xi):
        """largest x for which the remaining stages can kill U_k.  rows = dim R_k(s), r1 = dim R_(k+1)(s), both only while X = 0;
        one = a new stage was used since b = 1; f_xi: alpha, beta, rho were the first rows"""
        cap = 99
        if b == 2 and al == 2: cap = lem5 if be == 2 else lem4
        if b == 1 and f_xi: return (0, ())
        best = (0, ())
        def take(gain, nxt, name):
            nonlocal best
            v, seq = nxt
            if v + gain > best[0]: best = (v + gain, (name,) + seq)
        z = (0, 0) if zero else None
        # alpha
        if al < 2:
            if not zero:
                # new (X stays 0)
                R = rows + 1
                if R <= lem6 and (al + 1 > 1 or R <= 3): take(1, rest(b + 1, al + 1, be, False, R, r1, False, False), 'alpha new')
                take(0, rest(b, al + 1, be, True, 0, 0, one, f_xi), 'alpha old')
            else:
                take(1, rest(b + 1, al + 1, be, True, 0, 0, False, f_xi), 'alpha new')
                take(0, rest(b, al + 1, be, True, 0, 0, False, f_xi), 'alpha old')
        for kind in ('beta', 'rho'):
            if kind == 'beta' and be == 2: continue
            nb = be + (kind == 'beta')
            if not zero:
                if al == 0: continue                                   # before the first alpha R_k(s) = 0
                if kind == 'rho' and be == 0: continue                 # the first stage of R_(k+1) is a beta
                R, r = rows + 1, r1 + 1
                allfour = al == 2 and be == 2
                ok = (nb > 1 or r <= 2) and (al > 1 or not q3 or R <= 3) and (not (al == 2 and nb == 2) or R <= lem6) and (not allfour or R <= limit)
                if ok and not (b == 1 and one): take(1, rest(b, al, nb, False, R, r, b == 1, al == 1 and be == 1 and r1 == 1 and kind == 'rho' or f_xi), kind + ' new')
                if b > 1 and (not allfour or R <= limit): take(0, rest(b - 1, al, nb, True, 0, 0, False, f_xi), kind + ' down')
            else:
                if not (b == 1 and one): 
                    if kind == 'beta' or b == 1: take(1, rest(b, al, nb, True, 0, 0, b == 1, f_xi), kind + ' new')
                    elif cap < 99: pass                                 # many rho in a row: bounded by cap below
                    else: raise ValueError('no bound for rho with b = %d, alpha %d' % (b, al))
                if b > 1: take(0, rest(b - 1, al, nb, True, 0, 0, False, f_xi), kind + ' down')
                if kind == 'beta': take(0, rest(b, al, nb, True, 0, 0, one, f_xi), 'beta without effect')
        if cap < 99 and zero: return (cap, ('<= %d by Lemma %d' % (cap, 5 if be == 2 else 4),))
        if cap < best[0]: return (cap, ('cap %d' % cap,))
        return best
    return rest(1, 0, 0, False, 0, 0, False, False)
for text, kw in [('notes as written (Lemma 6 with 7)', {}), ('with the repaired Lemma 6 (the down stage counts as a row)', dict(limit=7)), ('control: without Lemma 5 (Lemma 4 instead)', dict(lem5=4)), ('control: without Lemma 5, repaired Lemma 6', dict(lem5=4, limit=7))]:
    v, seq = largest(**kw); print('%-62s k <= %d   %s' % (text, v, ', '.join(seq)))
