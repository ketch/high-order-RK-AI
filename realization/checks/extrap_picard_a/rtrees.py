"""Rooted trees, written independently for check A of extrap_picard (2026-12-11).

A tree is stored as a sorted tuple of child ids (ids index the global list TREES).
TREES[0] is the single node (empty tuple). Trees are generated order by order,
each tree of order q as a nonincreasing multiset of child ids with orders summing to q-1.
"""
from math import prod

TREES = [()]      # child-id tuples
ORDER = [1]
GAMMA = [1]
BY_ORDER = {1: [0]}


def _multisets(budget, max_id, ids_sorted):
    """Yield nonincreasing tuples of tree ids (ids <= max_id) whose orders sum to budget."""
    if budget == 0:
        yield ()
        return
    for t in ids_sorted:
        if t > max_id:
            continue
        o = ORDER[t]
        if o > budget:
            continue
        for rest in _multisets(budget - o, t, ids_sorted):
            yield (t,) + rest


def build(qmax):
    q = max(BY_ORDER) + 1
    while q <= qmax:
        ids_sorted = sorted(range(len(TREES)), reverse=True)
        new = []
        for ch in _multisets(q - 1, len(TREES) - 1, ids_sorted):
            new.append(ch)
        BY_ORDER[q] = []
        for ch in new:
            tid = len(TREES)
            TREES.append(tuple(sorted(ch)))
            ORDER.append(q)
            GAMMA.append(q * prod(GAMMA[c] for c in ch))
            BY_ORDER[q].append(tid)
        q += 1


KNOWN_COUNTS = [1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842, 4766, 12486, 32973, 87811, 235381]

if __name__ == "__main__":
    build(14)
    for q in range(1, 15):
        n = len(BY_ORDER[q])
        assert n == KNOWN_COUNTS[q - 1], (q, n)
        assert len(set(TREES[i] for i in BY_ORDER[q])) == n
    print("tree counts 1..14 match OEIS A000081:", [len(BY_ORDER[q]) for q in range(1, 15)])
