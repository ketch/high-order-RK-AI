"""Check of lower7/NOTES.md 2.1: the coefficient matrix of beta (order n-1) in the order-n conditions at the rows
u o . is triangular when u is ordered by decreasing root degree, with diagonal 1 + (leaf children of the root of u),
and rank L_n = T_{n-1}.  L_n computed by effb's cut code (coefficient of beta(u) in E(t), alpha(.) = 1)."""
from fractions import Fraction
from effb import trees, cuts, canon
for n in range(3, 9):
    tn, us = trees(n), trees(n - 1)
    def coef(t, u):
        c = 0
        for (forest, trunk), m in cuts(t).items():
            if trunk == u and forest == ((),): c += m          # alpha(.) beta(u), alpha(.) = 1
            if trunk == () and forest == (u,): c -= m          # - beta(u) e(.)
        return c
    L = {(t, u): coef(t, u) for t in tn for u in us}
    us_sorted = sorted(us, key=lambda u: -len(u))
    rows = [canon(u + ((),)) for u in us_sorted]
    # entries of row u o . at columns w != u must have root degree > deg(u)
    ok_tri = all(L[(rows[i], w)] == 0 or w == us_sorted[i] or len(w) > len(us_sorted[i]) for i in range(len(us)) for w in us)
    ok_diag = all(L[(rows[i], us_sorted[i])] == 1 + sum(1 for c in us_sorted[i] if c == ()) for i in range(len(us)))
    print(f"n = {n}: T_n = {len(tn)}, T_(n-1) = {len(us)}; off-diagonal entries only at larger root degree: {ok_tri}; "
          f"diagonal = 1 + leaf children of root: {ok_diag}")
