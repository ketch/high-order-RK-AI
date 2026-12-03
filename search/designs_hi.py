"""Stepanov-type designs for orders 11 and 12 (FUTURE_TASKS item 6). Stage indices are 1-based.

Weights sit on a quadrature rule of degree >= p - 1:
  - Lobatto with n nodes has degree 2n - 3:  n = 7 for p = 11, 12  (5 interior nodes th[1..5]);
  - right Radau with n nodes has degree 2n - 2: n = 6 for p = 11 only (5 interior nodes, b_1 = 0); p = 12
    would need n = 7 (6-point Radau has degree 10 < 11; make() asserts the degree).
Layout of a design: stage 1 (c = 0), opening stages with b = 0 and free nodes, given stage orders,
then interior quadrature nodes in a given sequence (labels 1..5; a label may repeat, giving a node
cluster), each with imposed stage order q; last stage c = 1 with stage order q.
Names: {lob|rad}{s}_p{p}_o{opening orders}_q{q}_seq{labels}[_u{unweighted positions}]
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from designs import build  # noqa: E402
from structured import gauss_lobatto, radau_right  # noqa: E402

LOB7, _ = gauss_lobatto(7)          # 0, th1..th5, 1
RAD6, _ = radau_right(6)            # r1..r5, 1


def make(rule, p, open_orders, seq, q, unweighted=(), qlast=None):
    """q: stage order of the interior stages, an int or one value per position of seq.
    unweighted: positions in seq (0-based) whose stages get b = 0 (e.g. first visits of a
    cluster, as Stepanov's stages 7 and 8). qlast: stage order of the last stage (default max q)."""
    qs = list(q) if not isinstance(q, int) else [q] * len(seq)
    degree = 2 * 7 - 3 if rule == "lob" else 2 * 6 - 2      # LOB7 / RAD6
    assert degree >= p - 1, f"{rule} rule has degree {degree}, B({p}) needs {p - 1}"
    assert len(qs) == len(seq)
    s = 1 + len(open_orders) + len(seq) + 1
    inner = LOB7[1:-1] if rule == "lob" else RAD6[:-1]
    nodes, orders = {}, {}
    weighted = {s} | ({1} if rule == "lob" else set())
    for k, o in enumerate(open_orders):
        orders[2 + k] = o
    first = 2 + len(open_orders)
    for k, lab in enumerate(seq):
        st = first + k
        nodes[st] = inner[lab - 1]
        orders[st] = qs[k]
        if k not in unweighted:
            weighted.add(st)
    nodes[s] = 1.0
    orders[s] = qlast if qlast is not None else max(qs)
    qtag = str(q) if isinstance(q, int) else "".join(map(str, qs))
    name = (f"{rule}{s}_p{p}_o{''.join(map(str, open_orders))}_q{qtag}_seq{''.join(map(str, seq))}"
            + (f"_u{''.join(map(str, unweighted))}" if unweighted else ""))
    return build(name, s, p, nodes, weighted, orders)


DESIGNS = {}


def add(d):
    d["cp_method"] = "seq"        # structured2.consistent_point: start from row-by-row least squares
    d["cp_tries"] = 60
    d["cp_fallback"] = "incr"     # if that fails: structured2.incremental_point (stage-by-stage)
    DESIGNS[d["name"]] = d


# Stepanov's (15,10) pattern, written in this notation (check: equals designs.stepanov15 up to the rule):
# opening 1,2,3,3,3; interior 3,4,1,1,2,2,3,4 with q = 4, first visits of 3 and 4 unweighted.
# Order 11 analogues with 5 interior nodes:
for p in (11, 12):
    # (a) Stepanov-analog: opening to order 3, first visits of the high nodes unweighted, all doubled
    add(make("lob", p, (1, 2, 3, 3, 3), (3, 4, 5, 1, 1, 2, 2, 3, 4, 5), 5, unweighted=(0, 1, 2)))   # s = 17
    add(make("lob", p, (1, 2, 3, 3, 3), (3, 4, 5, 1, 1, 2, 2, 3, 4, 5), 4, unweighted=(0, 1, 2)))   # s = 17, q = 4
    # (b) longer opening with an order-4 layer, all interior nodes doubled
    add(make("lob", p, (1, 2, 3, 3, 3, 4, 4, 4, 4), (3, 4, 5, 1, 1, 2, 2, 3, 4, 5), 5, unweighted=(0, 1, 2)))  # s = 21
    add(make("lob", p, (1, 2, 3, 3, 3, 4, 4, 4, 4), (1, 1, 2, 2, 3, 3, 4, 4, 5, 5), 5))                     # s = 21
    # (c) generous: order-4 layer and an extra copy of two nodes (positive control candidates)
    add(make("lob", p, (1, 2, 3, 3, 3, 4, 4, 4, 4), (3, 4, 5, 1, 1, 2, 2, 3, 4, 5, 1, 5), 5, unweighted=(0, 1, 2)))  # s = 23
    add(make("lob", p, (1, 2, 3, 3, 3, 4, 4, 4, 4, 4), (3, 4, 5, 1, 1, 2, 2, 3, 4, 5, 2, 4), 5, unweighted=(0, 1, 2)))  # s = 24
    # (d) layered: first visits of the high nodes are an unweighted stage-order-4 layer, the rest q = 5
    add(make("lob", p, (1, 2, 3, 3, 3), (3, 4, 5, 1, 1, 2, 2, 3, 4, 5), (4, 4, 4, 5, 5, 5, 5, 5, 5, 5),
             unweighted=(0, 1, 2)))                                                                         # s = 17
    add(make("lob", p, (1, 2, 3, 3, 3), (1, 2, 3, 4, 5, 1, 2, 3, 4, 5), (4, 4, 4, 4, 4, 5, 5, 5, 5, 5),
             unweighted=(0, 1, 2, 3, 4)))                                                                   # s = 17
    add(make("lob", p, (1, 2, 3, 3, 3, 4), (3, 4, 5, 1, 1, 2, 2, 3, 4, 5), (4, 4, 4, 5, 5, 5, 5, 5, 5, 5),
             unweighted=(0, 1, 2)))                                                                         # s = 18
    add(make("lob", p, (1, 2, 3, 3, 3, 4, 4), (1, 2, 3, 4, 5, 1, 2, 3, 4, 5), (4, 4, 4, 4, 4, 5, 5, 5, 5, 5),
             unweighted=(0, 1, 2, 3, 4)))                                                                   # s = 19
    # Radau versions of (a) and (b); order 11 only (6-point Radau cannot satisfy B(12))
    if p == 11:
        add(make("rad", p, (1, 2, 3, 3, 3), (3, 4, 5, 1, 1, 2, 2, 3, 4, 5), 5, unweighted=(0, 1, 2)))
        add(make("rad", p, (1, 2, 3, 3, 3, 4, 4, 4, 4), (3, 4, 5, 1, 1, 2, 2, 3, 4, 5), 5, unweighted=(0, 1, 2)))

# (e) 19-20 stages (2026-12-03), derived from rad21 (2 successes in the first 88 pilot starts) and lob23:
# shorter order-4 layer in the opening, and/or fewer doubled interior nodes; q = 5, first visits of the
# high nodes 3, 4, 5 unweighted. Order 11 only for now.
for rule, op, sq in (("rad", (1, 2, 3, 3, 3, 4, 4, 4), (3, 4, 5, 1, 1, 2, 2, 3, 4, 5)),       # rad20
                     ("rad", (1, 2, 3, 3, 3, 4, 4), (3, 4, 5, 1, 1, 2, 2, 3, 4, 5)),          # rad19
                     ("rad", (1, 2, 3, 3, 3, 4, 4, 4, 4), (3, 4, 5, 1, 2, 2, 3, 4, 5)),       # rad20, single 1
                     ("rad", (1, 2, 3, 3, 3, 4, 4, 4, 4), (3, 4, 5, 1, 1, 2, 3, 4, 5)),       # rad20, single 2
                     ("rad", (1, 2, 3, 3, 3, 4, 4, 4), (3, 4, 5, 1, 2, 2, 3, 4, 5)),          # rad19, single 1
                     ("rad", (1, 2, 3, 3, 3, 4, 4, 4, 4), (3, 4, 5, 1, 2, 3, 4, 5)),          # rad19, no doubles
                     ("lob", (1, 2, 3, 3, 3, 4, 4, 4), (3, 4, 5, 1, 1, 2, 2, 3, 4, 5)),       # lob20
                     ("lob", (1, 2, 3, 3, 3, 4, 4), (3, 4, 5, 1, 1, 2, 2, 3, 4, 5)),          # lob19
                     ("rad", (1, 2, 3, 3, 3, 4, 4, 4), (3, 4, 5, 1, 1, 2, 3, 4, 5))):         # rad19, single 2
    # (the last one is the 20-stage success rad20_..._o12333444_..._seq3451122345 with node 2 not doubled)
    d = make(rule, 11, op, sq, 5, unweighted=(0, 1, 2))
    add(d)
    d["cp_method"] = "incr"       # these build only with structured2.incremental_point: call it directly

# (f) 18 stages (manager, 2026-12-03 evening), derived from the two 19-stage successes
# lob19 o1233344 seq3451122345 (7/14357) and rad19 o12333444 seq345112345 (3/14468): drop one opening stage
# or one doubled interior node. q = 5, first visits of nodes 3, 4, 5 unweighted. Order 11.
for rule, op, sq in (("lob", (1, 2, 3, 3, 3, 4), (3, 4, 5, 1, 1, 2, 2, 3, 4, 5)),          # lob19 minus an opening 4
                     ("lob", (1, 2, 3, 3, 3, 4, 4), (3, 4, 5, 1, 1, 2, 3, 4, 5)),          # lob19, node 2 single
                     ("lob", (1, 2, 3, 3, 3, 4, 4), (3, 4, 5, 1, 2, 2, 3, 4, 5)),          # lob19, node 1 single
                     ("rad", (1, 2, 3, 3, 3, 4, 4), (3, 4, 5, 1, 1, 2, 3, 4, 5)),          # rad19 minus an opening 4
                     ("rad", (1, 2, 3, 3, 3, 4, 4, 4), (3, 4, 5, 1, 2, 3, 4, 5)),          # rad19, no doubles
                     ("rad", (1, 2, 3, 3, 3, 4), (3, 4, 5, 1, 1, 2, 2, 3, 4, 5))):         # rad, short opening, both doubled
    d = make(rule, 11, op, sq, 5, unweighted=(0, 1, 2))
    add(d)
    d["cp_method"] = "incr"

if __name__ == "__main__":
    for n, d in DESIGNS.items():
        print(n, "s =", len(d["node"]))
