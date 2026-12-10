"""own13.py: independent count of N(g,h) for checks/growth13_a (checker a). Imports nothing from the repository.

Every last stage of R_k is one event. Events (letters): 'a' alpha new, 'A' alpha old, 'b' beta new, 'B' beta down, 'o' beta without
effect (only when X != 0), 'r' rho new, 'R' rho down. Rho stages without effect and pivots of F_k change nothing and are not events.
While X = 0 the state keeps the numbers of alpha, beta and rows so far and the first rows as a string while there are at most two
(that is all the rules look at); after X != 0 only a summary.

Base rules ([S2] with [CS2]):
 (a) R_k = 0 before the first alpha: while X = 0 and kappa = 0 only alpha events.
 (b) the first last stage of R_(k+1) is a beta: no rho before the first beta.
 (c) X becomes != 0 only at an old alpha or a down stage; 'o' needs X != 0.
 down needs kappa >= 1 (kappa = -1 means U_k = 0: no new stage later, same as stopping).
 L1 exact block (no alpha, beta or down stage inside): at most 2 kappa + 1 new stages, 2 kappa while X = 0.
 L2 kappa = 0: at most one new stage between alpha/down stages.
 L3 X = 0, exactly one beta so far: at most two rows of R_(k+1) (rows that are not alpha).
 L4 X = 0, exactly one alpha so far: at most three rows ([CS2] stronger Lemma 4, [G11] Lemma 1).
Six rules of growth13 (each can be switched off):
 last  the last beta is not used while an alpha is still to come          ([CK11] 2.2)
 m2    X = 0, two alpha and two beta so far: at most 7 rows                ([G10] Lemma 6)
       a rho down stage at such a state (X = 0 before it): at most 7 rows including it  ([CK10] 2.2, Lemma 6')
 m3    X = 0, two alpha and three beta so far: at most 11 rows             ([G11] Lemma 3)
 l45   state with kappa = 1 and no alpha to come: at most 4 further new stages; if also no beta to come: at most 2
                                                                           ([G10] Lemma 4 (ii) repaired in [CK10] 2.1; Lemma 5)
 fxi   the first three rows are alpha, beta, rho (all new, X = 0): at every later state with kappa = 0 no further new stage
                                                                           ([S2] Lemma 4 case (a) = (Q3) of [G10]; [S2] Lemma 2)
 abr   the rows so far are alpha, beta (X = 0): the next row is not a rho down stage   ([G12] Section 3 (b))
python3 own13.py   prints the tables and the comparisons"""
import sys
from functools import lru_cache
sys.setrecursionlimit(100000)
RULES = ('last', 'm2', 'm3', 'l45', 'fxi', 'abr')


def solver(rules=RULES, rowcap=None):
    R = set(rules)
    rowcap = dict(rowcap or {})                       # extra hypothetical bounds {(alphas, betas): rows} while X = 0
    if 'm2' in R: rowcap[(2, 2)] = min(7, rowcap.get((2, 2), 10**9))
    if 'm3' in R: rowcap[(2, 3)] = min(11, rowcap.get((2, 3), 10**9))

    def ok0(hist):                                     # rules for a prefix while X = 0 (hist = (first rows, alphas, betas, rows))
        pre, na, nb, rows = hist
        if nb == 1 and rows - na > 2: return False                 # L3
        if na == 1 and rows > 3: return False                      # L4
        if rows > rowcap.get((na, nb), 10**9): return False
        return True

    @lru_cache(None)
    def V(X, hist, kap, ga, gb, nbused, run, run0, ev):
        # X: 0 or 1; hist: (string of the rows if at most two, else '*'; alphas; betas; rows) while X = 0 (else None); kap = kappa; ga, gb: alpha, beta to come; nbused: betas used;
        # run: new rho stages in the present exact block; run0: new stages since the last alpha/down; ev: fxi flag
        if ev and kap == 0: return 0
        best = 0
        def add(c):
            if X: return None
            pre, na, nb, rows = hist
            return (pre + c if rows < 2 else '*', na + (c == 'a'), nb + (c == 'b'), rows + 1)
        def tryit(w, nX, nhist, nkap, nga, ngb, nnb, nrun, nrun0, nev):
            nonlocal best
            if nrun > (2*nkap + 1 if nX else 2*nkap): return
            if nkap == 0 and nrun0 > 1: return
            if not nX and not ok0(nhist): return
            best = max(best, w + V(nX, nhist, nkap, nga, ngb, nnb, nrun, nrun0, nev))
        if ga:
            tryit(1, X, add('a'), kap + 1, ga - 1, gb, nbused, 0, 0, ev)          # alpha new
            tryit(0, 1, None, kap, ga - 1, gb, nbused, 0, 0, ev)                                       # alpha old
        if not X and kap == 0: return best                                                          # (a)
        if gb and not ('last' in R and gb == 1 and ga > 0):
            tryit(1, X, add('b'), kap, ga, gb - 1, nbused + 1, 0, run0 + 1, ev)   # beta new
            if kap: tryit(0, 1, None, kap - 1, ga, gb - 1, nbused + 1, 0, 0, ev)                       # beta down
            if X: tryit(0, 1, None, kap, ga, gb - 1, nbused + 1, 0, run0, ev)                          # beta without effect
        if nbused:                                                                                   # (b)
            nev = ev or ('fxi' in R and not X and hist[0] == 'ab')
            tryit(1, X, add('r'), kap, ga, gb, nbused, run + 1, run0 + 1, nev)    # rho new
            if kap:
                forbid = False
                if not X and 'abr' in R and hist[0] == 'ab': forbid = True
                if not X and 'm2' in R and hist[1] == 2 and hist[2] == 2 and hist[3] + 1 > 7: forbid = True
                if not forbid: tryit(0, 1, None, kap - 1, ga, gb, nbused, 0, 0, ev)                    # rho down
        if 'l45' in R and kap == 1 and ga == 0:
            best = min(best, 4 if gb else 2)
        return best

    return lambda g, h: V(0, ('', 0, 0, 0), 0, g, h, 0, 0, 0, False)


if __name__ == '__main__':
    P = [(g, h) for g in range(2, 7) for h in range(2, 9) if g + h <= 12]
    full = solver()
    T = {gh: full(*gh) for gh in P}
    print('all six rules, N(g,h):')
    for g in range(2, 7): print('  g = %d:' % g, ' '.join('h=%d:%d' % (h, T[(g, h)]) for h in range(2, 9) if (g, h) in T))
    base = solver(())
    B = {gh: base(*gh) for gh in P}
    print('no new rule, N(g,h):')
    for g in range(2, 7): print('  g = %d:' % g, ' '.join('h=%d:%d' % (h, B[(g, h)]) for h in range(2, 9) if (g, h) in B))
    key = [(2, 2), (2, 3), (2, 4), (2, 5), (3, 2), (3, 3), (3, 4), (4, 2), (4, 3), (5, 2)]
    print('leave one rule out (N at', key, '):')
    for r in RULES:
        f = solver(tuple(x for x in RULES if x != r)); print('  without %-5s' % r, [f(*gh) for gh in key])
    for r in RULES:
        f = solver((r,)); print('  only    %-5s' % r, [f(*gh) for gh in key])
    print('  all          ', [T[gh] for gh in key])
    print('max N over pairs with g+h <= 6:', max(T[gh] for gh in P if sum(gh) <= 6), ' (without new rules:', max(B[gh] for gh in P if sum(gh) <= 6), ')')
