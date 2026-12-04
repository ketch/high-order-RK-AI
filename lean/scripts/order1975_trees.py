"""Checks for Sec. 3 of Butcher (1975) (blueprint Sec. 3). Exact rational arithmetic.

1. T' (Butcher's definition) = rooted caterpillars with >= 2 vertices (RTree.IsCat), up to order 11.
2. word -> tree (spine) is a bijection from words of length L onto T' trees of order L+2.
3. Phi recursion (3.2)-(3.5) on t_w equals b^T (w d) (checked symbolically, small s).
4. 1/gamma_{m,n}(t_w) from (3.6) equals lamG(m,w) * catMom(n,|w|+m); gamma_{1,0} = gamma on T'.
5. Moment identities behind Lemmas 3.4, 3.5, 3.7, 3.8 and the annihilating rows/columns
   beta, gamma (rows) and delta, eps (columns) used in Theorem 4.3.
"""
import itertools
from math import factorial
from fractions import Fraction as Fr
import sympy as sp
from order1975_engine import catMom, lamG, cond_value, words

LEAF = ()


def canon(children):
    return tuple(sorted(children))


def all_trees(maxorder):
    """All rooted trees (canonical nested sorted tuples) by order."""
    by = {1: {LEAF}}
    for n in range(2, maxorder + 1):
        S = set()
        # multiset of children with total order n-1
        def parts(rem, minkey, acc):
            if rem == 0:
                S.add(canon(acc)); return
            for k in range(1, rem + 1):
                for t in sorted(by[k]):
                    key = (k, t)
                    if minkey is not None and key < minkey:
                        continue
                    parts(rem - k, key, acc + [t])
        parts(n - 1, None, [])
        by[n] = S
    return by


def order(t):
    return 1 + sum(order(u) for u in t)


def gamma(t):
    g = order(t)
    for u in t:
        g *= gamma(u)
    return g


def is_cat(t):
    nonleaf = [u for u in t if u != LEAF]
    return len(nonleaf) <= 1 and all(is_cat(u) for u in t)


def tprime(maxorder):
    """Butcher's T': bushes [tau^{1+l}] and closure under t -> [t tau^l]."""
    T = set()
    for l in range(0, maxorder - 1):
        T.add(canon([LEAF] * (1 + l)))
    changed = True
    while changed:
        changed = False
        for t in list(T):
            for l in range(0, maxorder):
                u = canon([t] + [LEAF] * l)
                if order(u) <= maxorder and u not in T:
                    T.add(u); changed = True
    return {t for t in T if order(t) <= maxorder}


def spine(w):
    if len(w) == 0:
        return canon([LEAF])
    if w[0] == 'A':
        return canon([spine(w[1:])])
    return canon(list(spine(w[1:])) + [LEAF])


# (3.6) gamma_{m,n} on T' via the decomposition t = [u tau^l] or bush
def decompose(t):
    nonleaf = [u for u in t if u != LEAF]
    l = len(t) - len(nonleaf)
    if not nonleaf:
        return ('bush', l - 1)       # [tau^{1+l'}], l' = l-1
    return ('ext', nonleaf[0], l)    # [u tau^l]


def gamma_m0(t, m):
    d = decompose(t)
    if d[0] == 'bush':
        l = d[1]
        return (1 + l + m) * factorial(m)
    u, l = d[1], d[2]
    return (order(u) + l + m) * gamma_m0(u, m)


def gamma_mn(t, m, n):
    r = order(t)
    return Fr(factorial(r + m + n - 1), factorial(r + m - 1)) * gamma_m0(t, m)


def main():
    MAXO = 11
    by = all_trees(MAXO)
    counts = [len(by[k]) for k in range(1, MAXO + 1)]
    print("number of rooted trees by order 1..%d:" % MAXO, counts)
    Tp = tprime(MAXO)
    cats = {t for k in range(2, MAXO + 1) for t in by[k] if is_cat(t)}
    print("T' == caterpillars of order 2..%d:" % MAXO, Tp == cats, "(|T'| = %d)" % len(Tp))
    noncat_in_T = [t for t in Tp if not is_cat(t)]
    assert Tp == cats and not noncat_in_T
    # Table 1 remark: all trees of order <= 5 except tau and [[tau]^2] are in T'
    excl = [t for k in range(1, 6) for t in by[k] if t not in Tp]
    print("trees of order <= 5 not in T':", excl)
    assert sorted(excl) == sorted([LEAF, canon([canon([LEAF]), canon([LEAF])])])
    # bijection words -> T'
    for L in range(0, MAXO - 1):
        img = [spine(w) for w in itertools.product('AC', repeat=L)]
        assert len(set(img)) == len(img) == 2 ** L, L
        assert set(img) == {t for t in Tp if order(t) == L + 2}, L
    print("spine: words of length L <-> T' trees of order L+2 (bijection), L <= %d: OK" % (MAXO - 2))
    # gamma_{m,n} vs moment form; gamma_{1,0} = gamma
    for w in words(MAXO - 2):
        t = spine(w)
        assert gamma_mn(t, 1, 0) == gamma(t)
        for m in range(0, 6):
            for n in range(0, 6):
                if m == 0:
                    continue  # (3.6) is stated for m >= 1
                assert Fr(1) / gamma_mn(t, m, n) == cond_value(m, n, w), (w, m, n)
    print("1/gamma_{m,n}(t_w) == lamG(m,w)*catMom(n,|w|+m), |w|<=%d, 1<=m<=5, 0<=n<=5: OK" % (MAXO - 2))
    print("gamma_{1,0} == gamma on T': OK")
    # moment identities
    for w in words(8):
        for m in range(0, 7):
            for n in range(0, 7):
                v = lambda x: cond_value(m, n, tuple(x))
                assert v(('A',) + w) == cond_value(m, n + 1, w)                       # Lemma 3.4
                assert v(w + ('A',)) == cond_value(m + 1, n, w)                       # Lemma 3.5
                assert (v(w) - v(('C',) + w)) / (n + 1) == cond_value(m, n + 1, w)    # Lemma 3.7
                assert v(w + ('C',)) / (m + 1) == cond_value(m + 1, n, w)             # Lemma 3.8
                assert v(('A',) + w) - v(('A', 'C') + w) - (n + 2) * v(('A', 'A') + w) == 0   # beta row
                assert v(w) - v(('C',) + w) - (n + 1) * v(('A',) + w) == 0            # gamma row
                assert v(w + ('C',)) - (m + 1) * v(w + ('A',)) == 0                    # delta column
                assert v(w + ('C', 'A')) - (m + 2) * v(w + ('A', 'A')) == 0            # eps column
    print("moment identities (Lemmas 3.4, 3.5, 3.7, 3.8; beta, gamma, delta, eps), |w|<=8, 0<=m,n<=6: OK")
    # lamG(1, w) = lam(w) of Defs.lean (lam [] = 1, lam (A::w) = lam w/(|w|+2))
    def lam(w):
        if not w: return Fr(1)
        return lam(w[1:]) / (len(w) + 1) if w[0] == 'A' else lam(w[1:])
    assert all(lamG(1, w) == lam(w) for w in words(10))
    print("lamG(1,w) == lam(w): OK")
    # Phi recursion (3.2)-(3.5) == b^T (w d), symbolic, s = 6 (stages 2..6)
    s = 6
    idx = range(2, s + 1)
    a = {(i, j): sp.Symbol('a%d%d' % (i, j)) for i in idx for j in idx if j < i}
    b = {i: sp.Symbol('b%d' % i) for i in idx}
    c = {i: sp.Symbol('c%d' % i) for i in idx}
    d = {i: sp.Symbol('d%d' % i) for i in idx}
    def phi(t):  # stage values phi_i(t) per (3.3), (3.5)
        dc = decompose(t)
        if dc[0] == 'bush':
            l = dc[1]
            return {i: sum(a[i, j] * c[j] ** l * d[j] for j in idx if j < i) for i in idx}
        u, l = dc[1], dc[2]
        pu = phi(u)
        return {i: sum(a[i, j] * c[j] ** l * pu[j] for j in idx if j < i) for i in idx}
    def Phi(t):
        dc = decompose(t)
        if dc[0] == 'bush':
            l = dc[1]
            return sum(b[i] * c[i] ** l * d[i] for i in idx)
        u, l = dc[1], dc[2]
        pu = phi(u)
        return sum(b[i] * c[i] ** l * pu[i] for i in idx)
    def actw(w, v):
        for Z in reversed(w):
            if Z == 'A':
                v = {i: sum(a[i, j] * v[j] for j in idx if j < i) for i in idx}
            else:
                v = {i: c[i] * v[i] for i in idx}
        return v
    for w in words(5):
        lhs = Phi(spine(w))
        wd = actw(w, d)
        rhs = sum(b[i] * wd[i] for i in idx)
        assert sp.expand(lhs - rhs) == 0, w
    print("Phi(t_w) from (3.2)-(3.5) == b^T (w d) (w acting with free c on d), |w|<=5, s=6: OK")


if __name__ == '__main__':
    main()
