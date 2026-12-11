"""Exact rational ranks of all Hankel blocks (j + k <= p-1) of gamma_beta for the curve of curve_exact.py at
th = 1/20 and th = -3/7, p = 5, 6 (direct check, without the Schur-complement formulation)."""
from fractions import Fraction as F
import cat


def rank_exact(M):
    M = [row[:] for row in M]; r = 0; nr = len(M); nc = len(M[0])
    for c in range(nc):
        piv = next((i for i in range(r, nr) if M[i][c] != 0), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        for i in range(nr):
            if i != r and M[i][c] != 0:
                f = M[i][c] / M[r][c]
                M[i] = [M[i][k] - f * M[r][k] for k in range(nc)]
        r += 1
    return r


for th in (F(1, 20), F(-3, 7)):
    for p in (5, 6):
        trees = cat.caterpillars(p)
        beta = {t: F(0) for t in trees}
        beta[cat.word_tree("A")] = th
        for w, v in zip(("AAA", "ACA", "CAA", "CCA"), (-th / 120 + th ** 2 / 2, -th / 60 - th ** 2,
                                                     -th / 40 - th ** 2 / 2, -th / 20 - 3 * th ** 2)):
            beta[cat.word_tree(w)] = v
        g = cat.conjugate(beta, trees, F(1))
        gw = lambda w: g[cat.word_tree(w)]
        prof = {(j, k): rank_exact(cat.block(gw, j, k)) for j in range(p) for k in range(p - j)}
        ok = all(r == min(j, k) + 1 for (j, k), r in prof.items())
        print("th=%s p=%d: classical profile %s; gamma([.]) - 1/2 = %s, gamma at C A 1 minus e: %s"
              % (th, p, ok, gw("A") - F(1, 2), gw("CA") - F(1, 3)))
