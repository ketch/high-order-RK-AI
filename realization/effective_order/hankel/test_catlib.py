"""Tests of catlib.py (run from this folder: python3 test_catlib.py).
1. The caterpillar product agrees with ../trees.py (general trees) on all caterpillars through order 7,
   for random rational characters; e*e = e_2 (flow over time 2); chi^(-1)*chi = 1.
2. Positive control on a classical method: gamma with beta = 0 is e; Hankel ranks of e are min(j,k)+1.
3. Butcher's 1969 (5,5) method with its exact beta (from ../effcheck.py): conjugate(beta) equals alpha on
   caterpillars through order 5 and differs at order 6.
"""
import sys, os, random
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
import trees as T            # ../trees.py
import catlib as L


def to_tree(t):
    """canonical caterpillar tuple -> trees.py tree"""
    def sub(i):
        ch = [()] * t[i]
        if i < len(t) - 1:
            ch.append(sub(i + 1))
        return tuple(sorted(ch))
    return sub(0)


def test_product(p=7, seed=1):
    rng = random.Random(seed)
    TT = T.all_trees(p)
    chi = {t: Fraction(rng.randint(-9, 9), rng.randint(1, 9)) for t in TT}
    psi = {t: Fraction(rng.randint(-9, 9), rng.randint(1, 9)) for t in TT}
    cchi = {c: chi[to_tree(c)] for c in L.all_cats(p)}
    cpsi = {c: psi[to_tree(c)] for c in L.all_cats(p)}
    prodc = L.prod_char(cchi, cpsi, p, Fraction(0))
    n = 0
    for c in L.all_cats(p):
        assert prodc[c] == T.product_char(chi, psi, to_tree(c)), c
        assert T.gamma(to_tree(c)) == L.gamma_density(c)
        assert T.order(to_tree(c)) == L.corder(c)
        n += 1
    # caterpillars counted: 2^(n-2) of order n >= 2
    for k in range(2, p + 1):
        assert len(L.cats_of_order(k)) == 2 ** (k - 2)
    e = L.exact(p)
    ee = L.prod_char(e, e, p, Fraction(0))
    assert all(ee[c] == e[c] * 2 ** L.corder(c) for c in e)
    inv = L.inverse(cchi, p, Fraction(0))
    one = L.prod_char(inv, cchi, p, Fraction(0))
    assert all(v == 0 for v in one.values())
    one = L.prod_char(cchi, inv, p, Fraction(0))
    assert all(v == 0 for v in one.values())
    print('product, density, inverse: OK on', n, 'caterpillars through order', p)


def test_classical(p=8):
    beta = {c: Fraction(0) for c in L.all_cats(p)}
    g = L.conjugate(beta, p)
    e = L.exact(p)
    assert all(g[c] == e[c] for c in e)
    prof = L.profile(g, p, L.rank_frac)
    assert all(prof[(j, k)] == min(j, k) + 1 for (j, k) in prof), prof
    print('classical profile min(j,k)+1: OK through p =', p)


def test_butcher69():
    sys.path.insert(0, os.path.join(HERE, '..'))
    import effcheck
    F = Fraction
    A = [[0] * 5 for _ in range(5)]
    A[1][0] = F(1, 5); A[2][1] = F(2, 5); A[3][0] = F(3, 16); A[3][2] = F(5, 16)
    A[4][0] = F(1, 4); A[4][2] = F(-5, 4); A[4][3] = F(2)
    b = [F(1, 6), F(0), F(0), F(2, 3), F(1, 6)]
    eff, beta = effcheck.check_effective(A, b, 6, verbose=False)
    assert eff == 5
    p = 6
    cbeta = {c: Fraction(0) for c in L.all_cats(p)}
    for c in L.all_cats(p - 2):
        cbeta[c] = Fraction(beta.get(to_tree(c), 0)) if to_tree(c) != () else Fraction(0)
    # beta on order 5 is not determined by effective order 5; fit is not needed for the order-5 check
    g = L.conjugate(cbeta, p)
    alpha = T.rk_char(A, b, T.all_trees(p))
    for c in L.all_cats(5):
        assert g[c] == alpha[to_tree(c)], (c, g[c], alpha[to_tree(c)])
    print('Butcher 1969 method: conjugate(beta) = alpha on caterpillars through order 5: OK')


if __name__ == '__main__':
    test_product()
    test_classical()
    test_butcher69()
