"""Stepanov-type designs. Stage indices in this file are 1-based, as in the papers.

Command line: python3 designs.py NAME nstarts seed outdir
"""
import itertools
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from structured import gauss_lobatto, radau_right, run_design  # noqa: E402

LOB6, _ = gauss_lobatto(6)          # 0, th2, th3, th4, th5, 1 (th2 < th3 < th4 < th5)
RAD5, _ = radau_right(5)            # r1 < r2 < r3 < r4 < 1


def build(name, s, p, nodes, weighted, orders, D1=True):
    """nodes: dict stage -> value (stages not listed are free); equal-node pairs are derived from
    identical fixed values; weighted: set of stages with b allowed nonzero; orders: dict stage -> q."""
    node = [None] * s
    for i, v in nodes.items():
        node[i - 1] = v
    node[0] = 0.0
    return {
        "name": name,
        "node": node,
        "weighted": [i + 1 in weighted for i in range(s)],
        "order": [orders.get(i + 1, 1) for i in range(s)],
        "equal": [],
        "D1": D1,
        "p": p,
    }


def stepanov15():
    """Stepanov's eq. (5.10) structure for order 10 (the c3 = 2c4/3, a52 = a62 = 0 choices not imposed)."""
    th = LOB6
    nodes = {7: th[3], 13: th[3], 8: th[4], 14: th[4], 9: th[1], 10: th[1], 11: th[2], 12: th[2], 15: 1.0}
    weighted = {1, 9, 10, 11, 12, 13, 14, 15}
    orders = {2: 1, 3: 2, 4: 3, 5: 3, 6: 3}
    orders.update({i: 4 for i in range(7, 16)})
    return build("stepanov15_p10", 15, 10, nodes, weighted, orders)


def lobatto13(seq, n_open=5, open_orders=(1, 2, 3, 3, 3), q=4, unweighted_first_visits=False):
    """13-stage, order-9 design: stage 1 (c=0, weighted), n_open opening stages with b=0, then
    interior Lobatto nodes in the order given by seq (indices 1..4 into th2..th5), then c=1."""
    th = LOB6
    s = 13
    assert 1 + n_open + len(seq) + 1 == s
    nodes, weighted, orders = {}, {1, s}, {}
    for k, o in enumerate(open_orders):
        orders[2 + k] = o
    first = 2 + n_open
    seen = set()
    for k, idx in enumerate(seq):
        st = first + k
        nodes[st] = th[idx]
        orders[st] = q
        if not (unweighted_first_visits and idx not in seen and seq.count(idx) > 1):
            weighted.add(st)
        seen.add(idx)
    nodes[s] = 1.0
    orders[s] = q
    name = f"lob13_o{''.join(map(str, open_orders))}_q{q}_seq{''.join(map(str, seq))}"
    if unweighted_first_visits:
        name += "_uw"
    return build(name, s, 9, nodes, weighted, orders)


def radau13(seq, n_open=5, open_orders=(1, 2, 3, 3, 3), q=4):
    """As lobatto13, but b_1 = 0 and the weights sit on the 5-point right Radau nodes."""
    r = RAD5
    s = 13
    assert 1 + n_open + len(seq) + 1 == s
    nodes, weighted, orders = {}, {s}, {}
    for k, o in enumerate(open_orders):
        orders[2 + k] = o
    first = 2 + n_open
    for k, idx in enumerate(seq):
        nodes[first + k] = r[idx - 1]
        orders[first + k] = q
        weighted.add(first + k)
    nodes[s] = 1.0
    orders[s] = q
    name = f"rad13_o{''.join(map(str, open_orders))}_q{q}_seq{''.join(map(str, seq))}"
    return build(name, s, 9, nodes, weighted, orders)


def stepanov_like_sequences(npairs, nslots):
    """Sequences of interior-node indices 1..4 of length nslots in which every index appears and
    exactly npairs indices appear twice."""
    out = []
    for pairs in itertools.combinations(range(1, 5), npairs):
        multiset = [1, 2, 3, 4] + list(pairs)
        if len(multiset) != nslots:
            continue
        out += sorted(set(itertools.permutations(multiset)))
    return [list(x) for x in out]


DESIGNS = {}


def register():
    d = stepanov15()
    DESIGNS[d["name"]] = d
    # Stepanov's own ordering pattern, shortened: first visits of th4, th5, then pairs, then repeats
    for seq in stepanov_like_sequences(2, 6):
        for maker in (lobatto13, radau13):
            dd = maker(seq)
            DESIGNS[dd["name"]] = dd


register()

if __name__ == "__main__":
    name, nstarts, seed, outdir = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    d = DESIGNS[name]
    n = run_design(d, d["p"], nstarts, seed, outdir)
    print(f"{name}: {n} solutions in {nstarts} starts")
