"""Checker A: independent construction of the RKN order conditions for y'' = f(y) from HNW I, Section II.14
(Definitions 14.2, 14.7, 14.11, Theorem 14.12, gamma from (2.17)), compared with realization/rkn/rkn_trees.py.

My representation (not the author's): a fat vertex is a sorted tuple of its meagre sons; a meagre son is
'L' (end vertex) or ('M', F) with F the fat son.  Order rho = number of all vertices.
gamma (HNW (2.17), Definition 2.10, for the underlying tree): gamma(v) = |subtree(v)| * prod gamma(children).
Phi_j (Definition 14.7): fat vertex k with m meagre end-vertices gives c_k^m; fat k connected via a meagre son
with fat l gives abar_kl.  Conditions (Theorem 14.12): bbar.Phi = 1/((rho+1) gamma) for rho <= p-1,
b.Phi = 1/gamma for rho <= p.  (HNW b = author's d, HNW bbar = author's b.)

Checks:
 1. number of SN-trees per order, and of 'linear' ones (each fat vertex has at most one meagre son with a fat son);
 2. gammas of orders <= 5 against HNW Table 14.3 (typed in by hand: t1..t13);
 3. the multiset of residuals (d.Phi - 1/gamma, b.Phi - 1/((rho+1)gamma)) at random rational tableaux equals the
    author's (rkn_trees.residuals_exact), for p <= 8 (all trees) and p <= 10 (linear trees).
"""
import sys
import random
from fractions import Fraction as Fr
from collections import Counter
from functools import lru_cache

sys.path.insert(0, sys.argv[1] if len(sys.argv) > 1 else '../../rkn')


def order_fat(F):
    return 1 + sum(order_meagre(m) for m in F)


def order_meagre(m):
    return 1 if m == 'L' else 1 + order_fat(m[1])


@lru_cache(maxsize=None)
def fat_trees(n):
    """all fat-rooted SN-trees with n vertices"""
    if n < 1:
        return ()
    # meagre sons: items of weight w: 'L' (w=1) or ('M', F) with F in fat_trees(w-1)
    items_by_w = {}
    for w in range(1, n):
        its = []
        if w == 1:
            its.append('L')
        else:
            its += [('M', F) for F in fat_trees(w - 1)]
        items_by_w[w] = sorted(its, key=repr)
    allitems = [(w, it) for w in range(1, n) for it in items_by_w[w]]
    allitems.sort(key=lambda x: repr(x[1]))
    out = []

    def rec(start, remaining, cur):
        if remaining == 0:
            out.append(tuple(cur))
            return
        for idx in range(start, len(allitems)):
            w, it = allitems[idx]
            if w <= remaining:
                rec(idx, remaining - w, cur + [it])     # multiset: allow repeats, nondecreasing index
    rec(0, n - 1, [])
    return tuple(out)


def gamma_fat(F):
    g = order_fat(F)
    for m in F:
        g *= gamma_meagre(m)
    return g


def gamma_meagre(m):
    if m == 'L':
        return 1
    return order_meagre(m) * gamma_fat(m[1])


def is_lin(F):
    kids = [m for m in F if m != 'L']
    return len(kids) <= 1 and all(is_lin(m[1]) for m in kids)


def phi(F, A, c):
    s = len(c)
    v = [Fr(1)] * s
    for m in F:
        if m == 'L':
            v = [v[i] * c[i] for i in range(s)]
        else:
            u = phi(m[1], A, c)
            v = [v[i] * sum(A[i][j] * u[j] for j in range(s)) for i in range(s)]
    return v


def my_residuals(A, c, d, b, p, linear=False):
    res = []
    for n in range(1, p + 1):
        for F in fat_trees(n):
            if linear and not is_lin(F):
                continue
            v = phi(F, A, c)
            g = gamma_fat(F)
            res.append(sum(d[i] * v[i] for i in range(len(c))) - Fr(1, g))
            if n <= p - 1:
                res.append(sum(b[i] * v[i] for i in range(len(c))) - Fr(1, (n + 1) * g))
    return Counter(res)


def rnd(rng):
    return Fr(rng.randint(-40, 40), rng.randint(1, 13))


if __name__ == '__main__':
    import rkn_trees as RT
    print('order, #SN-trees (mine), #SN-trees (author), #linear (mine), #linear (author)')
    ok = True
    for n in range(1, 13):
        mine = fat_trees(n)
        au = RT.trees_of_order(n)
        ml = sum(is_lin(F) for F in mine)
        al = sum(RT.is_linear(t) for t in au)
        print(n, len(mine), len(au), ml, al)
        ok &= (len(mine) == len(au) and ml == al)
    print('counts agree:', ok)
    hnw = sorted([1, 2, 3, 6, 4, 8, 24, 5, 10, 20, 30, 60, 120])     # HNW Table 14.3, t1..t13 (column gamma)
    mine_g = sorted(gamma_fat(F) for n in range(1, 6) for F in fat_trees(n))
    print('gammas orders <= 5 (mine):', mine_g, ' equal to HNW Table 14.3:', mine_g == hnw)
    rng = random.Random(12345)
    allok = True
    for trial in range(3):
        for s in (4, 6):
            A = [[rnd(rng) if j < i else Fr(0) for j in range(s)] for i in range(s)]
            c = [rnd(rng) for _ in range(s)]
            d = [rnd(rng) for _ in range(s)]
            b = [rnd(rng) for _ in range(s)]
            for p, lin in ((8, False), (10, True)):
                mine = my_residuals(A, c, d, b, p, lin)
                au = Counter(r for (_, _, r) in RT.residuals_exact(A, c, d, b, p, linear_only=lin))
                same = (mine == au)
                allok &= same
                print(f'trial {trial} s={s} p={p} linear_only={lin}: {sum(mine.values())} conditions; multisets equal: {same}')
    print('ALL residual multisets equal:', allok)
