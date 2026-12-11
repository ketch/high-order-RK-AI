"""Count of effective-order conditions visible in the cut-closed quotient T_m = {Gamma^j(v) : |v| <= m}
(Gamma(v) = [v]); count = sum_n (|T_n| - rank L_n restricted to T), p = 7..9.  Also all trees and caterpillars."""
import sys
sys.path.insert(0, "../check")
import eob
from fractions import Fraction

def Gam(v, j):
    for _ in range(j):
        v = (v,)
    return v

def rank_q(M):
    M = [[Fraction(x) for x in r] for r in M]
    r = 0
    ncol = len(M[0]) if M else 0
    for c in range(ncol):
        pr = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if pr is None: continue
        M[r], M[pr] = M[pr], M[r]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c] / M[r][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        r += 1
    return r

def count(Tset, p):
    tot = 0; per = []
    for n in range(1, p + 1):
        rows_all, cols_all, M = eob.L_matrix(n) if n >= 2 else ([()], [], [[]])
        rows = [t for t in rows_all if t in Tset]
        cols = [u for u in cols_all if u in Tset]
        if not cols:
            k = len(rows)
        else:
            ri = {t: i for i, t in enumerate(rows_all)}; ci = {u: j for j, u in enumerate(cols_all)}
            sub = [[M[ri[t]][ci[u]] for u in cols] for t in rows]
            k = len(rows) - rank_q(sub)
        per.append(k); tot += k
    return tot, per

for p in (7, 8, 9):
    alltr = set(eob.all_trees(p))
    print("p=%d all trees: %s" % (p, count(alltr, p)))
    cat = set(t for t in alltr if eob.is_caterpillar(t))
    print("p=%d caterpillars: %s" % (p, count(cat, p)))
    for m in (3, 4, 5, 6):
        V = [v for n in range(1, m + 1) for v in eob.trees_of_order(n)]
        Ts = set(eob.canon(Gam(v, j)) if False else Gam(v, j) for v in V for j in range(p) if eob.order(Gam(v, j)) <= p)
        # canonical form: Gamma of a canonical tree is canonical
        print("p=%d Gamma^j(v), |v|<=%d: %d trees, conditions %s" % (p, m, len(Ts), count(Ts, p)))
