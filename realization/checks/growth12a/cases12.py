"""Own enumeration of the case list in growth12, Section 3: all sequences of events for k = 8 with two alpha, two beta, any number of rho.
Only the STATEMENTS of the lemmas are used.  Phase 1 (no row acts as 0): every alpha, beta, rho adds one row.  s8 = first stage with K_8 != 0.  Phase 2: x, b as in growth10.
Rules.  P1 nothing before the first alpha; the first non-alpha is a beta; one beta: dim R_9 <= 2; one alpha: dim R_8 <= 3; all four special: dim R_8 <= 7.
 s8 is an old alpha or a down stage (beta/rho).  The last beta comes after the last alpha.
 (a) one beta before s8, s8 rho: dim R_9(s8) <= 2.  (b) before s8 exactly alpha, beta and s8 = rho: impossible.  (c) all four before s8 (then s8 = rho): dim R_8(s8) <= 7.
 P2: b >= 1 while x > 0; b = 1 and no alpha: at most one new stage; b = 2 and no alpha left: x <= 4 [G10, Lemma 4], and x <= 2 if also no beta is left [Lemma 5].
 (A down stage at b = 2 gives b = 1; new stages at b = 1 are limited by the rule above.)
Output: the sequences that reach x = 0.  DROP removes rules, as controls."""
import sys
from functools import lru_cache
def run(k, drop=()):
    out = set()
    @lru_cache(None)
    def finish(x, b, al, be, used):
        """can x reach 0?  used: a new stage has occurred in the present stretch with b = 1 and no alpha"""
        if x == 0: return True
        if b < 1: return False
        if b == 2 and al == 0 and x > 4: return False
        if b == 2 and al == 0 and be == 0 and x > 2: return False
        if al and finish(x - 1, b + 1, al - 1, be, 0): return True            # new alpha
        if al and finish(x, b, al - 1, be, 0): return True                    # old alpha
        for beta in (0, 1):
            if beta and (not be or (be == 1 and al)): continue                # the last beta comes after the last alpha
            if not (b == 1 and used) and finish(x - 1, b, al, be - beta, 1 if b == 1 else 0): return True
            if b > 1 and finish(x, b - 1, al, be - beta, 0): return True
            if beta and finish(x, b, al, be - 1, used): return True
        return False
    def phase1(seq):
        na, nb, nr = seq.count('A'), seq.count('B'), seq.count('R'); w = nb + nr; m = na + w
        if m > k: return
        if nb == 1 and w > 2 or na == 1 and m > 3 or (na == nb == 2 and m > 7): return
        if m == k: out.add((seq, 'K_8 = 0 always', 0)); return
        x = k - m
        # s8
        if na < 2 and finish(x, 1 + na, 1 - na, 2 - nb, 0): out.add((seq, 'old alpha', x))
        if na:
            for s in 'BR':
                if s == 'B' and (nb == 2 or nb == 1 and na == 1): continue
                if s == 'R' and nb == 0: continue
                if s == 'R' and nb == 1 and w + 1 > 2 and 'a' not in drop: continue
                if s == 'R' and seq == 'AB' and 'b' not in drop: continue
                if s == 'R' and na == nb == 2 and m + 1 > 7 and 'c' not in drop: continue
                if finish(x, na, 2 - na, 2 - nb - (s == 'B'), 0): out.add((seq, 'down stage ' + s, x))
        # continue without a row that acts as 0
        if na < 2: phase1(seq + 'A')
        if na and nb < 2 and not (nb == 1 and na == 1): phase1(seq + 'B')
        if nb: phase1(seq + 'R')
    phase1(''); return sorted(out)
for k, drop in ((8, ()), (9, ()), (8, ('a',)), (8, ('b',)), (8, ('c',)), (8, ('a', 'b', 'c')), (9, ('a', 'b', 'c')), (10, ('a', 'b', 'c'))):
    r = run(k, drop); print(f'k = {k}, rules dropped: {drop or "none"}: {len(r)} cases'); [print('   rows before s8:', s, '| s8:', t, '| x(s8) =', x) for s, t, x in r]
