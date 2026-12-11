"""Caterpillar analog of Butcher and Sanz-Serna (1996), Theorem 1: the map beta -> (gamma(t_w), w a C-leading word,
3 <= |t_w| <= p), gamma = beta*e*beta^(-1), is triangular by order, and its order-n diagonal block (beta on order n-1
-> gamma on C-leading trees of order n) is a constant square matrix.  We check that these blocks are invertible
(exact, over Q), so the C-leading values are free coordinates on the orbit of e on caterpillars, and the
A-leading values are polynomial functions of them.  Usage: python3 free_coords.py <p>"""
import sys
from fractions import Fraction as F
import catlib as L
from classical_locus import Dual
p = int(sys.argv[1])
for n in range(3, p + 1):
    src = L.cats_of_order(n - 1)
    tgt = sorted({L.word_tree(w) for w in L.words(n - 1) if len(w) == n - 1 and w[0] == 'C'})
    Atgt = sorted({L.word_tree(w) for w in L.words(n - 1) if len(w) == n - 1 and w[0] == 'A'})
    assert not set(tgt) & set(Atgt) and len(tgt) + len(Atgt) == len(L.cats_of_order(n))
    M = []
    for t0 in src:
        beta = {t: Dual(0, 1 if t == t0 else 0) for t in L.all_cats(n)}
        g = L.conjugate(beta, n, one=Dual(1), zero=Dual(0))
        M.append([g[t].b for t in tgt])
    print('order %d: %d beta unknowns (order %d), %d C-leading trees, rank %d' % (n, len(src), n - 1, len(tgt), L.rank_frac(M)))
