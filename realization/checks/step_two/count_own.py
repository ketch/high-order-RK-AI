"""Independent count for superlinear/step_two/NOTES.md.   Run: python3 count_own.py
Every last stage of V_k is one event; all kinds are enumerated explicitly (no domination argument).  Longest path over explicit states.
Rules, each with its source (NOTES.md):
  (a),(b)  V_k = 0 before the first free stage; the first last stage of V_{k+1} is a b-stage
  (c)      while X = 0 every stage is free new, regular new, or turns X on (free old, down)
  L1       exact block: <= 2 kappa + 1 new stages, <= 2 kappa if X = 0        L2: kappa = 0: <= 1 new stage between free/down stages
  L3       X = 0 and one b-stage: dim V_{k+1} <= l3  (3 in the notes; 2 is proved in CHECK.md)
  L4       X = 0, one free stage, four rows: the last three are b-stages ('notes'), or: at most three rows ('strong', CHECK.md), or not used (None)"""
from collections import namedtuple
from functools import lru_cache
import sys, os
sys.setrecursionlimit(10**6)
St = namedtuple('St', 'X kap free bl bused dimV1 rows run run0')
# X: nonzero rows with zero moments?  free, bl: free and b-stages still to come; bused: b-stages so far; dimV1: dim V_{k+1}(s) while X = 0
# rows: kinds of the rows so far while X = 0 and exactly one free stage (else None); run: new stages in the present exact block; run0: new stages since the last free/down stage
def make(l3=3, l4='notes', l1=lambda kap, X: 2*kap + 1 if X else 2*kap, l2=True):
    def allowed(t):
        if t.run > l1(t.kap, t.X): return False
        if l2 and t.kap == 0 and t.run0 > 1: return False
        if not t.X and t.bused == 1 and l3 is not None and t.dimV1 > l3: return False
        if t.rows is not None and len(t.rows) >= 4:
            if l4 == 'strong': return False
            if l4 == 'notes' and t.rows[1:4] != 'bbb': return False
        return True
    def events(s):
        if s.free:
            first = not s.X and s.kap == 0
            yield 1, s._replace(kap=s.kap + 1, free=s.free - 1, rows='f' if first else None, run=0, run0=0)       # free, new
            yield 0, s._replace(X=1, free=s.free - 1, rows=None, run=0, run0=0, dimV1=0)                           # free, old
        if not s.X and s.kap == 0: return                                                                          # (a)
        for b in (0, 1):
            if b and not s.bl or not b and not s.bused: continue                                                   # (b)
            t = s._replace(bl=s.bl - b, bused=s.bused + b)
            yield 1, t._replace(run=0 if b else s.run + 1, run0=s.run0 + 1, dimV1=0 if s.X else s.dimV1 + 1,       # regular new
                                rows=None if s.rows is None else s.rows + 'nb'[b])
            if s.kap: yield 0, t._replace(X=1, kap=s.kap - 1, rows=None, run=0, run0=0, dimV1=0)                   # down (kappa = -1: Z is everything, no new stage later)
            if s.X and b: yield 0, t._replace(run=0)                                                               # neither Z nor W grows (non-b: the state does not change)
    @lru_cache(None)
    def best(s): return max([0] + [w + best(t) for w, t in events(s) if allowed(t)])
    return lambda g, h: best(St(0, 0, g, h, 0, 0, None, 0, 0))
notes = make(); better = make(l3=2); strong = make(l3=2, l4='strong')
if __name__ == '__main__':
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../superlinear/step_two')); import count
    print('lemmas of the notes, g = 1..6, h = 1..6')
    for g in range(1, 7):
        r = [notes(g, h) for h in range(1, 7)]; assert r == [count.N(g, h) for h in range(1, 7)], (g, r); print(g, r)
    print('equal to count.py for all g, h <= 6')
    for name, f in [('Lemma 3 with 2', better), ('Lemma 3 with 2, Lemma 4 strong', strong), ('Lemma 3 with 2, no Lemma 4', make(l3=2, l4=None)), ('Lemma 3 with 2, no Lemma 2', make(l3=2, l2=False)), ('Lemma 3 with 2, no Lemmas 2, 4', make(l3=2, l4=None, l2=False)), ('no Lemma 4', make(l4=None)), ('no Lemma 3', make(l3=None)), ('no Lemmas 3, 4', make(l3=None, l4=None)),
                    ('Lemma 1 as 2k+1 only, no 3, 4', make(None, None, lambda k, X: 2*k + 1)), ('only S^2 = 0: 2k+2, no 2, 3, 4', make(None, None, lambda k, X: 2*k + 2, False))]:
        print(f'{name:36s} N(2,2..5) = {[f(2, h) for h in range(2, 6)]}  N(3,2) = {f(3, 2)}  N(g,2g+1), g = 2..4: {[f(g, 2*g + 1) for g in (2, 3, 4)]}')
    noL2 = make(l2=False); print("pairs g, h <= 5 at which Lemma 2 lowers N (notes; without it):", {(g, h): (notes(g, h), noL2(g, h)) for g in range(1, 6) for h in range(1, 6) if notes(g, h) != noL2(g, h)})
