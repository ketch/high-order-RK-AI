"""Rooted trees for check B (own code, independent of realization/dirk/low_c1).

A tree is identified by an integer id. trees[id] = (order, children) where children is a sorted tuple of
child ids (with repetition). Trees of order n are generated as multisets of trees whose orders sum to n-1,
built by choosing children in non-increasing id order (so each multiset is produced once).
gamma(t) = |t| * prod gamma(children).
"""
from functools import lru_cache


def build_trees(pmax):
    trees = []          # list of (order, children)
    by_order = {}       # order -> list of ids

    def multisets(total, max_id, ids_upto):
        # multisets of tree ids <= max_id (non-increasing) with orders summing to total
        if total == 0:
            yield ()
            return
        for tid in range(max_id, -1, -1):
            o = trees[tid][0]
            if o <= total:
                for rest in multisets(total - o, tid, ids_upto):
                    yield (tid,) + rest

    for n in range(1, pmax + 1):
        by_order[n] = []
        if n == 1:
            trees.append((1, ()))
            by_order[1].append(0)
            continue
        current = len(trees)
        for ms in multisets(n - 1, current - 1, current):
            trees.append((n, tuple(sorted(ms))))
            by_order[n].append(len(trees) - 1)
    gam = []
    for (o, ch) in trees:
        g = o
        for c in ch:
            g *= gam[c]
        gam.append(g)
    return trees, gam, by_order


if __name__ == "__main__":
    tr, gam, bo = build_trees(10)
    counts = [len(bo[n]) for n in range(1, 11)]
    print("trees per order 1..10:", counts)
    assert counts == [1, 1, 2, 4, 9, 20, 48, 115, 286, 719], counts
    # sanity: sum over trees of order n of n!/(gamma * symmetry) = n^(n-1)?  use instead the identity
    # sum_{|t|=n} alpha(t) = (n-1)!, alpha = n!/(gamma*sigma); sigma = symmetry factor
    from math import factorial
    sig = []
    for (o, ch) in tr:
        s = 1
        from collections import Counter
        for c, m in Counter(ch).items():
            s *= sig[c] ** m * factorial(m)
        sig.append(s)
    for n in range(1, 11):
        tot = sum(factorial(n) // (gam[t] * sig[t]) for t in bo[n])
        assert tot == factorial(n - 1), (n, tot)
    print("alpha(t) sums = (n-1)! for n = 1..10: ok")
