"""count13.py: largest number N(g,h) of new stages (= largest k) allowed by the CHECKED lemmas of [S2], [G10], [G11] (and new ones
of growth13/NOTES.md, switched on by options) when d_(k+1)-d_k = g and d_(k+2)-d_(k+1) = h.

Event model and rules (a), (b), (c), L1, L2, L3 (with 2), L4 (strong) exactly as in ../checks/step_two/count_own.py (checked).
New rules, each switched by a flag:
  'last'  the last beta comes after the last alpha                ([CK11] = ../checks/growth11a/CHECK.md, 2.2)
  'm2'    X = 0, two alpha and two beta used: at most 7 rows      ([G10] Lemma 6); a rho down stage there needs <= 6 rows before it ([CK10] 2.2, Lemma 6')
  'm3'    X = 0, two alpha and three beta used: at most 11 rows   ([G11] Lemma 3)
  'l45'   b = 2 (kappa = 1) and no alpha later: at most 4 more new stages ([G10] Lemma 4, repaired in [CK10] 2.1);
          if also no beta later: at most 2 ([G10] Lemma 5)
  'fxi'   if the first three rows (X = 0) are alpha, beta, rho, every later state with b = 1 has x = 0 ([G10] (Q3), as in [CK10] cases.py)
  'abr'   rows alpha, beta (X = 0), then a rho cannot be a down stage ([G12] = ../growth12/NOTES.md, Section 3, fact (b))
  further bounds for rows with X = 0, given as a dict {(alphas used, betas used): bound}  (option rows=..., for new lemmas)
Controls: with no new rule the table of count_own.better must be reproduced; with 'last','m2','l45','fxi' N(2,2) = 8 (9 without 'fxi') ([CK10] cases.py);
with 'last','m2','m3','l45' N(2,3) = 13 ([CK11] cases11.py).
python3 count13.py           prints the tables"""
from collections import namedtuple
from functools import lru_cache
import sys
sys.setrecursionlimit(10**6)
St = namedtuple('St', 'X kap free bl bused run run0 au rows fxi')
# X: rows acting as 0 exist; kap = b-1; free, bl: alphas, betas still to come; bused: betas so far; run: new stages in the present exact block;
# run0: new stages since the last free/down stage; au, rows: alphas used and rows of R_k so far (only while X = 0; then every row is new)
ALL = ('last', 'm2', 'm3', 'l45', 'fxi', 'abr')
def make(flags=(), rows=None, trace=False, caps=None):
    flags = set(flags); rows = dict(rows or {})
    if 'm2' in flags: rows[(2, 2)] = min(rows.get((2, 2), 10**9), 7)
    if 'm3' in flags: rows[(2, 3)] = min(rows.get((2, 3), 10**9), 11)
    def allowed(t):
        if t.run > (2*t.kap + 1 if t.X else 2*t.kap): return False                     # L1
        if t.kap == 0 and t.run0 > 1: return False                                       # L2
        if not t.X:
            if t.au == 1 and t.rows > 3: return False                                    # L4 strong ([S2] check) = [G11] Lemma 1
            if t.bused == 1 and t.rows - t.au > 2: return False                          # L3 with 2
            if t.rows > rows.get((t.au, t.bused), 10**9): return False
        return True
    def events(s):
        if s.free:
            yield 'A+', 1, s._replace(kap=s.kap + 1, free=s.free - 1, run=0, run0=0, au=None if s.X else s.au + 1, rows=None if s.X else s.rows + 1)
            yield 'A0', 0, s._replace(X=1, free=s.free - 1, run=0, run0=0, au=None, rows=None)
        if not s.X and s.kap == 0: return                                                 # (a)
        for b in (0, 1):
            if b and not s.bl or not b and not s.bused: continue                          # (b)
            if b and s.bl == 1 and s.free and 'last' in flags: continue                   # last beta after last alpha
            t = s._replace(bl=s.bl - b, bused=s.bused + b); nm = 'B' if b else 'r'
            fx = s.fxi or ('fxi' in flags and not s.X and not b and s.au == 1 and s.bused == 1 and s.rows == 2)   # rows alpha, beta, rho
            yield nm + '+', 1, t._replace(run=0 if b else s.run + 1, run0=s.run0 + 1, rows=None if s.X else s.rows + 1, fxi=fx)
            if s.kap:
                bad = (not s.X and not b and 'm2' in flags and s.au == 2 and s.bused == 2 and s.rows + 1 > 7)   # Lemma 6'
                bad = bad or (not s.X and not b and 'abr' in flags and s.au == 1 and s.bused == 1 and s.rows == 2)  # [G12] 3 (b)
                if not bad: yield nm + 'd', 0, t._replace(X=1, kap=s.kap - 1, run=0, run0=0, au=None, rows=None)
            if s.X and b: yield 'B0', 0, t._replace(run=0)
    @lru_cache(None)
    def best(s):
        if s.fxi and s.kap == 0: return (0, '[x=0]')                                    # (Q3): rho acts as f(xi); b = 1 gives W = t^dP_m, so W = 0
        r = max([(0, '')] + [(w + v, e + ' ' + q) for e, w, t in events(s) if allowed(t) for v, q in [best(t)]])
        if 'l45' in flags and s.kap == 1 and not s.free:
            cap = 2 if not s.bl else 4
            if r[0] > cap: r = (cap, '[<=%d]' % cap)
        if caps and not s.free and (s.kap, s.bl == 0) in caps:                         # hypothetical / new bounds: kappa, no alpha later, (no beta later)
            cap = caps[(s.kap, s.bl == 0)]
            if r[0] > cap: r = (cap, '[<=%d*]' % cap)
        return r
    f = lambda g, h: best(St(0, 0, g, h, 0, 0, 0, 0, 0, False))
    return f if trace else (lambda g, h: f(g, h)[0])
if __name__ == '__main__':
    sys.path.insert(0, '../checks/step_two'); import count_own
    base = make(); P = [(g, h) for g in range(2, 6) for h in range(2, 7)]
    assert all(base(g, h) == count_own.better(g, h) for g, h in P); print('control: without new rules = count_own.better for g = 2..5, h = 2..6')
    t = make(('last', 'm2', 'l45', 'fxi'), trace=True); print('control: last, m2, l45, fxi: N(2,2) =', t(2, 2))
    t = make(ALL, trace=True); print('control: all checked rules: N(2,2) =', t(2, 2), ' N(2,3) =', t(2, 3))
    for name, fl in [('[S2] only (count_own.better)', ()), ('+ last', ('last',)), ('+ last, l45', ('last', 'l45')), ('all checked rules', ALL)]:
        f = make(fl); print('%-30s' % name, ' '.join('N(%d,%d)=%d' % (g, h, f(g, h)) for g, h in [(2, 2), (2, 3), (2, 4), (2, 5), (3, 2), (3, 3), (3, 4), (4, 2), (4, 3), (5, 2)]))
    t = make(ALL, trace=True)
    for gh in [(2, 4), (3, 3), (3, 2), (4, 2)]: print('worst sequence', gh, t(*gh))
