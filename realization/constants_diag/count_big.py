"""count_big.py: the event model of ../growth13/count13.py (make(ALL, rows, caps)) with an exact state reduction, so that N(g,h)
can be computed for large g, h.  Same events, same rules; only fields whose exact value can no longer affect any rule are capped:
  run0 -> min(run0, 2)       (only 'run0 > 1' is tested, and run0 only grows between resets)
  while X = 1: bused -> min(bused, 1), au = rows = None (as in count13)  (only 'bused == 0' is tested when X = 1)
  while X = 0: rows is stored as (au, nonalpha = rows - au); au -> min(au, AUC), nonalpha -> min(nonalpha, NAC), bused -> min(bused, BUC)
     with AUC, BUC, NAC chosen above every threshold that occurs in the rules (checked at run time against the rows dict).
caps: dict {(kappa, no beta later): bound}, applied as in count13 (at states with no alpha later).  capfn: optional function
kappa -> bound applied at (kappa, no beta later = True) for every kappa (for the scenarios with caps at all kappa).
Validation: test_big.py compares with count13.make for all g + h <= 12 under several rule sets."""
from functools import lru_cache
import sys, threading
sys.setrecursionlimit(10**7)
ALL = ('last', 'm2', 'm3', 'l45', 'fxi', 'abr')
def make(flags=ALL, rows=None, caps=None, capfn=None, capfnF=None, trace=False):
    flags = set(flags); rows = dict(rows or {})
    if 'm2' in flags: rows[(2, 2)] = min(rows.get((2, 2), 10**9), 7)
    if 'm3' in flags: rows[(2, 3)] = min(rows.get((2, 3), 10**9), 11)
    AUC = max([3] + [a + 1 for a, b in rows]); BUC = max([3] + [b + 1 for a, b in rows])
    NAC = max([4] + [v + 1 for v in rows.values()])
    caps = dict(caps or {})
    # state: (X, kap, free, bl, bused, run, run0, au, na, fxi);  au, na = -1 when X = 1
    def canon(X, kap, free, bl, bused, run, run0, au, na, fxi):
        run0 = min(run0, 2)
        if X: return (1, kap, free, bl, min(bused, 1), run, run0, -1, -1, fxi)
        return (0, kap, free, bl, min(bused, BUC), run, run0, min(au, AUC), min(na, NAC), fxi)
    def allowed(t):
        X, kap, free, bl, bused, run, run0, au, na, fxi = t
        if run > (2*kap + 1 if X else 2*kap): return False                       # L1
        if kap == 0 and run0 > 1: return False                                    # L2
        if not X:
            rw = au + na
            if au == 1 and rw > 3: return False                                   # L4 strong
            if bused == 1 and na > 2: return False                                # L3 with 2 (rows - au = na)
            if rw > rows.get((au, bused), 10**9): return False
        return True
    def events(s):
        X, kap, free, bl, bused, run, run0, au, na, fxi = s
        if free:
            yield 'A+', 1, canon(X, kap + 1, free - 1, bl, bused, 0, 0, -1 if X else au + 1, -1 if X else na, fxi)
            yield 'A0', 0, canon(1, kap, free - 1, bl, bused, 0, 0, -1, -1, fxi)
        if not X and kap == 0: return                                             # (a)
        for b in (0, 1):
            if b and not bl or not b and not bused: continue                      # (b)
            if b and bl == 1 and free and 'last' in flags: continue                # last
            nbl, nbu = bl - b, bused + b; nm = 'B' if b else 'r'
            fx = fxi or ('fxi' in flags and not X and not b and au == 1 and bused == 1 and au + na == 2)
            yield nm + '+', 1, canon(X, kap, free, nbl, nbu, 0 if b else run + 1, run0 + 1, -1 if X else au, -1 if X else na + 1, fx)
            if kap:
                bad = (not X and not b and 'm2' in flags and au == 2 and bused == 2 and au + na + 1 > 7)
                bad = bad or (not X and not b and 'abr' in flags and au == 1 and bused == 1 and au + na == 2)
                if not bad: yield nm + 'd', 0, canon(1, kap - 1, free, nbl, nbu, 0, 0, -1, -1, fxi)
            if X and b: yield 'B0', 0, canon(X, kap, free, nbl, nbu, 0, run0, au, na, fxi)
    @lru_cache(None)
    def best(s):
        X, kap, free, bl, bused, run, run0, au, na, fxi = s
        if fxi and kap == 0: return (0, '[x=0]') if trace else 0
        if trace:
            r = max([(0, '')] + [(w + v, e + ' ' + q) for e, w, t in events(s) if allowed(t) for v, q in [best(t)]])
        else:
            r = max([0] + [w + best(t) for e, w, t in events(s) if allowed(t)])
        val = r[0] if trace else r
        if 'l45' in flags and kap == 1 and not free:
            cap = 2 if not bl else 4
            if val > cap: val = cap; r = (cap, '[<=%d]' % cap) if trace else cap
        if not free:
            cp = caps.get((kap, bl == 0))
            if capfn is not None and bl == 0 and kap >= 1: cp = min(cp if cp is not None else 10**9, capfn(kap))
            if capfnF is not None and kap >= 1: cp = min(cp if cp is not None else 10**9, capfnF(kap, bl == 0))
            if cp is not None and val > cp: val = cp; r = (cp, '[<=%d*]' % cp) if trace else cp
        return r
    f = lambda g, h: best(canon(0, 0, g, h, 0, 0, 0, 0, 0, False))
    f.cache = best
    return f
