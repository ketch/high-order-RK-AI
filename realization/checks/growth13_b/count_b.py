"""count_b.py -- checker b's own event count for realization/growth13/NOTES.md.   Run: python3 -B count_b.py
Written from the statements of [S2] (superlinear/step_two/NOTES.md, with the sharper Lemma 3 of checks/step_two/CHECK.md) and the six
rules listed in growth13/NOTES.md, Section 2, without reading growth13/count13.py.

Events: every last stage of R_k (= stage that is not a pivot of F_k).  kappa = b-1, x = dim U_k (not tracked; the value is the number of
new stages, which is k for a real sequence).
  alpha new: kappa+1 | alpha old: X := 1 | beta or rho new: kappa same | down (kappa >= 1): kappa-1, X := 1 | beta without effect (X = 1)
Base rules (from [S2], [CS2]):
  (a)  no non-free event before the first alpha while X = 0 (X = 0 and kappa = 0 <=> no alpha yet)
  (b)  the first non-free event is a beta
  L1   exact block (no free, down, beta stage inside): <= 2 kappa new stages if X = 0, <= 2 kappa + 1 if X = 1
  L2   kappa = 0: <= 1 new stage since the last free or down stage
  L3   X = 0 and exactly one beta used: dim R_(k+1) <= 2
  L4   X = 0 and exactly one alpha used: 'notes' = rows 2..4 are betas if there are 4 rows; 'strong' = at most 3 rows
New rules (growth13/NOTES.md, Section 2), each switchable:
  last  an alpha needs a beta after it (the last beta comes after the last alpha)
  m2    X = 0, exactly 2 alpha and 2 beta used: rows <= 7; a rho down stage with X = 0 before it and 2 alpha, 2 beta used: <= 6 rows before it
  m3    X = 0, exactly 2 alpha and 3 beta used: rows <= 11
  l45   kappa = 1 and no alpha left: at most 4 more new stages; if also no beta left: at most 2
  fxi   first three rows (X = 0) alpha, beta, rho: at every later state with kappa = 0 no more new stages
  abr   first two rows alpha, beta (X = 0): if the third row is a rho, it is not a down stage
Option complete=True: only sequences that use all g alpha and all h beta count (real sequences do); default False (as in count_own.py).
"""
import sys
from functools import lru_cache
sys.setrecursionlimit(10**6)
NEG = -10**9
ALL = frozenset(['last', 'm2', 'm3', 'l45', 'fxi', 'abr'])


def make(rules=frozenset(), l3=2, l4='notes', complete=False, rows=None):
    """rows: optional dict {(na, nb): bound} of extra row bounds while X = 0 (for sensitivity runs only)"""
    rules = frozenset(rules)

    def N(g, h, want_path=False, seq=None):
        @lru_cache(None)
        def best(X, kap, fa, fb, nrow, v1, run, run0, pat, fx):
            na, nb = g - fa, h - fb
            cap = 10**9
            if 'fxi' in rules and fx and kap == 0: cap = 0
            if 'l45' in rules and kap == 1 and fa == 0: cap = min(cap, 2 if fb == 0 else 4)
            r = 0 if (not complete or (fa == 0 and fb == 0)) else NEG
            for w, t in moves(X, kap, fa, fb, nrow, v1, run, run0, pat, fx, na, nb):
                if ok(t): r = max(r, w + best(*t))
            return min(r, cap) if r > NEG // 2 else NEG

        def ok(t):
            X, kap, fa, fb, nrow, v1, run, run0, pat, fx = t
            na, nb = g - fa, h - fb
            if run > (2*kap + 1 if X else 2*kap): return False                      # L1
            if kap == 0 and run0 > 1: return False                                   # L2
            if not X:
                if nb == 1 and l3 is not None and v1 > l3: return False              # L3
                if na == 1 and l4 == 'strong' and nrow > 3: return False             # L4 strong
                if na == 1 and l4 == 'notes' and nrow >= 4 and pat[1:4] != 'BBB': return False
                if 'm2' in rules and na == 2 and nb == 2 and nrow > 7: return False
                if 'm3' in rules and na == 2 and nb == 3 and nrow > 11: return False
                if rows and (na, nb) in rows and nrow > rows[(na, nb)]: return False
            return True

        def addpat(pat, c):
            return pat + c if len(pat) < 4 else pat

        def moves(X, kap, fa, fb, nrow, v1, run, run0, pat, fx, na, nb):
            # alpha
            if fa and not ('last' in rules and fb == 0):
                if X:
                    yield 1, (1, kap + 1, fa - 1, fb, 0, 0, 0, 0, '#', fx)                 # new
                    yield 0, (1, kap, fa - 1, fb, 0, 0, 0, 0, '#', fx)                     # old
                else:
                    p2 = addpat(pat, 'A')
                    yield 1, (0, kap + 1, fa - 1, fb, nrow + 1, v1, 0, 0, p2, fx)
                    yield 0, (1, kap, fa - 1, fb, 0, 0, 0, 0, '#', fx)
            if not X and kap == 0: return                                                  # (a)
            for isb in (1, 0):
                if isb and not fb: continue
                if not isb and nb == 0: continue                                           # (b)
                fb2 = fb - isb
                c = 'B' if isb else 'r'
                # new
                if X:
                    t = (1, kap, fa, fb2, 0, 0, 0 if isb else run + 1, run0 + 1, '#', fx)
                else:
                    p2 = addpat(pat, c)
                    fx2 = fx or ('fxi' in rules and p2[:3] == 'ABr' and nrow == 2)
                    t = (0, kap, fa, fb2, nrow + 1, v1 + 1, 0 if isb else run + 1, run0 + 1, p2, fx2)
                yield 1, t
                # down
                if kap >= 1:
                    allowed = True
                    if not X and not isb:
                        if 'abr' in rules and pat == 'AB': allowed = False
                        if 'm2' in rules and na == 2 and nb == 2 and nrow > 6: allowed = False
                    if allowed:
                        yield 0, (1, kap - 1, fa, fb2, 0, 0, 0, 0, '#', fx)
                # without effect (only a beta changes the state; X = 1 only)
                if X and isb:
                    yield 0, (1, kap, fa, fb2, 0, 0, 0, run0, '#', fx)
        s0 = (0, 0, g, h, 0, 0, 0, 0, '', False)
        if seq is not None:                # legality of a given sequence (tokens as in want_path); returns its value, or a reason
            s, tot = s0, 0
            for i, tok in enumerate(seq.split()):
                if tok.startswith('['): continue
                X, kap, fa, fb = s[:4]
                for w, t in moves(*s, g - fa, h - fb):
                    kind = 'A' if t[2] < fa else ('B' if t[3] < fb else 'r')
                    mark = '+' if w else ('d' if t[1] < kap else ('o' if kind == 'A' else '0'))
                    if kind + mark == tok: break
                else: return 'token %d (%s) is not a possible event' % (i, tok)
                if not ok(t): return 'token %d (%s) violates a rule' % (i, tok)
                s, tot = t, tot + w
            return tot, best(*s)           # value of the sequence, and the largest possible remainder after it
        v = best(*s0)
        if want_path:                      # one optimal sequence: A/B/r = alpha/beta/rho; + new, o old, d down, 0 without effect; [<=c] a cap
            seq, s, val = [], s0, v
            while val > 0:
                X, kap, fa, fb = s[:4]
                cap = 10**9
                if 'fxi' in rules and s[9] and kap == 0: cap = 0
                if 'l45' in rules and kap == 1 and fa == 0: cap = min(cap, 2 if fb == 0 else 4)
                if cap == val: seq.append('[<=%d]' % cap)
                for w, t in moves(*s, g - fa, h - fb):
                    if ok(t) and w + best(*t) >= val:
                        kind = 'A' if t[2] < fa else ('B' if t[3] < fb else 'r')
                        mark = '+' if w else ('d' if t[1] < kap else ('o' if kind == 'A' else '0'))
                        seq.append(kind + mark); s, val = t, val - w; break
                else: raise AssertionError('no optimal move')
                if cap == val + w and seq[-1] != '[<=%d]' % cap and False: pass
            best.cache_clear()
            return v, ' '.join(seq)
        best.cache_clear()
        return v
    return N


if __name__ == '__main__':
    import time
    t0 = time.time()
    sys.path.insert(0, '../step_two')
    import count_own
    base = make()
    print('1. base model (no new rules, L3 = 2, L4 notes) against count_own.better, g = 2..5, h = 2..6')
    for g in range(2, 6):
        r = [base(g, h) for h in range(2, 7)]; ro = [count_own.better(g, h) for h in range(2, 7)]
        print(' g =', g, r, 'count_own.better:', ro, 'equal' if r == ro else 'DIFFERENT')
    strong = make(l4='strong')
    print(' L4 strong instead of notes, g = 2..5, h = 2..6:', [[strong(g, h) for h in range(2, 7)] for g in range(2, 6)])
    print(' complete sequences only, base:', [[make(complete=True)(g, h) for h in range(2, 7)] for g in range(2, 6)])
    print('time %.1f s' % (time.time() - t0))
