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

# (g) 18 stages, split-pair stage order 4 (order-11 searcher, 2026-12-04; idea from the manager's message, from a
# ChatGPT review: at order 11 the identities sum_i b_i c_i^j E_i = 0 and sum_i b_i E_i(t) E_i(u) = 0 force stage
# order 5 at singleton weighted nodes, but with two split weighted nodes the split stages may keep order-5
# defects, coupled as Delta_2 = rho Delta_1 with kappa_1 kappa_2 < 0). Layout of lob19/rad20 (seq 3451122345,
# first visits of 3, 4, 5 unweighted); the four stages at the split nodes 1, 2 get q = 4; the singleton weighted
# stages at nodes 3, 4, 5 and c = 1 keep q = 5; the unweighted first visits get q = 4 or 5. Opening of 6 stages.
for rule, op, qs in (("lob", (1, 2, 3, 3, 3, 4), (4, 4, 4, 4, 4, 4, 4, 5, 5, 5)),
                     ("rad", (1, 2, 3, 3, 3, 4), (4, 4, 4, 4, 4, 4, 4, 5, 5, 5)),
                     ("lob", (1, 2, 3, 3, 3, 3), (4, 4, 4, 4, 4, 4, 4, 5, 5, 5)),
                     ("rad", (1, 2, 3, 3, 3, 3), (4, 4, 4, 4, 4, 4, 4, 5, 5, 5)),
                     ("lob", (1, 2, 3, 3, 3, 4), (5, 5, 5, 4, 4, 4, 4, 5, 5, 5)),
                     ("rad", (1, 2, 3, 3, 3, 4), (5, 5, 5, 4, 4, 4, 4, 5, 5, 5)),
                     ("lob", (1, 2, 3, 3, 3), (4, 4, 4, 4, 4, 4, 4, 5, 5, 5)),         # 17 stages
                     ("rad", (1, 2, 3, 3, 3), (4, 4, 4, 4, 4, 4, 4, 5, 5, 5))):        # 17 stages
    d = make(rule, 11, op, (3, 4, 5, 1, 1, 2, 2, 3, 4, 5), qs, unweighted=(0, 1, 2), qlast=5)
    add(d)
    d["cp_method"] = "incr"
# (g, continued) more split nodes at stage order 4: all five interior nodes doubled and weighted (no unweighted
# stages; the quadratic identity then reads sum_g kappa_g Delta_g Delta_g^T = 0 over five pairs), or three split
# nodes 1, 2, 3 with unweighted first visits of 4, 5. The last stage (singleton weighted at c = 1) keeps q = 5.
for rule, op, sq, qs, u in (("lob", (1, 2, 3, 3, 3, 4), (1, 1, 2, 2, 3, 3, 4, 4, 5, 5), 4, ()),
                            ("rad", (1, 2, 3, 3, 3, 4), (1, 1, 2, 2, 3, 3, 4, 4, 5, 5), 4, ()),
                            ("lob", (1, 2, 3, 3, 3), (1, 1, 2, 2, 3, 3, 4, 4, 5, 5), 4, ()),          # 17 stages
                            ("lob", (1, 2, 3, 3, 3, 4), (4, 5, 1, 1, 2, 2, 3, 3, 4, 5), (4, 4, 4, 4, 4, 4, 4, 4, 5, 5), (0, 1)),
                            ("rad", (1, 2, 3, 3, 3, 4), (4, 5, 1, 1, 2, 2, 3, 3, 4, 5), (4, 4, 4, 4, 4, 4, 4, 4, 5, 5), (0, 1))):
    d = make(rule, 11, op, sq, qs, unweighted=u, qlast=5)
    add(d)
    d["cp_method"] = "incr"

# (h) 18 stages, stage order 5, one unweighted first visit dropped (order-11 searcher, 2026-12-04). Motivation:
# the successful rad19 design has a weighted singleton interior node (node 2), and by the identity
# sum_i b_i c_i^j E_i = 0 singleton weighted stages must have stage order 5 anyway. Here one of the unweighted
# first visits of nodes 3, 4, 5 is dropped (that node becomes a weighted singleton), keeping the 7- or 8-stage
# openings of the 19-stage successes.
for rule, op, sq in (("lob", (1, 2, 3, 3, 3, 4, 4), (4, 5, 1, 1, 2, 2, 3, 4, 5)),
                     ("lob", (1, 2, 3, 3, 3, 4, 4), (3, 5, 1, 1, 2, 2, 3, 4, 5)),
                     ("lob", (1, 2, 3, 3, 3, 4, 4), (3, 4, 1, 1, 2, 2, 3, 4, 5)),
                     ("rad", (1, 2, 3, 3, 3, 4, 4), (4, 5, 1, 1, 2, 2, 3, 4, 5)),
                     ("rad", (1, 2, 3, 3, 3, 4, 4, 4), (4, 5, 1, 1, 2, 3, 4, 5)),
                     ("rad", (1, 2, 3, 3, 3, 4, 4, 4), (3, 4, 1, 1, 2, 3, 4, 5)),
                     ("lob", (1, 2, 3, 3, 3, 4, 4, 4), (4, 5, 1, 1, 2, 3, 4, 5)),
                     ("lob", (1, 2, 3, 3, 3, 4, 4, 4), (3, 4, 1, 1, 2, 3, 4, 5))):
    d = make(rule, 11, op, sq, 5, unweighted=(0, 1))
    add(d)
    d["cp_method"] = "incr"

# (i) variants of the first 18-stage success lob18_p11_o123334_q4444444455_seq4511223345_u01 (screen 2026-12-04,
# start 156): three (or four) split weighted nodes at stage order 4 with unweighted first visits of the other
# nodes (also at stage order 4), the final visits of the unsplit nodes and c = 1 at stage order 5. Variants: the
# choice of split nodes, an all-order-3 opening, four split nodes, and 17-stage versions (opening 1,2,3,3,3).
Q9 = (4, 4, 4, 4, 4, 4, 4, 4, 5, 5)
Q10 = (4, 4, 4, 4, 4, 4, 4, 4, 4, 5)
for op, sq, qs, u in (((1, 2, 3, 3, 3, 3), (4, 5, 1, 1, 2, 2, 3, 3, 4, 5), Q9, (0, 1)),
                      ((1, 2, 3, 3, 3, 4), (3, 5, 1, 1, 2, 2, 4, 4, 3, 5), Q9, (0, 1)),       # splits 1, 2, 4
                      ((1, 2, 3, 3, 3, 4), (3, 4, 1, 1, 2, 2, 5, 5, 3, 4), Q9, (0, 1)),       # splits 1, 2, 5
                      ((1, 2, 3, 3, 3, 4), (1, 5, 2, 2, 3, 3, 4, 4, 1, 5), Q9, (0, 1)),       # splits 2, 3, 4
                      ((1, 2, 3, 3, 3, 4), (2, 4, 1, 1, 3, 3, 5, 5, 2, 4), Q9, (0, 1)),       # splits 1, 3, 5
                      ((1, 2, 3, 3, 3, 4), (5, 1, 1, 2, 2, 3, 3, 4, 4, 5), Q10, (0,)),         # splits 1-4
                      ((1, 2, 3, 3, 3), (4, 5, 1, 1, 2, 2, 3, 3, 4, 5), Q9, (0, 1)),          # 17 stages
                      ((1, 2, 3, 3, 3), (5, 1, 1, 2, 2, 3, 3, 4, 4, 5), Q10, (0,))):          # 17 stages
    d = make("lob", 11, op, sq, qs, unweighted=u, qlast=5)
    add(d)
    d["cp_method"] = "incr"

# (j) 17-stage candidates on the split-pair mechanism of (i) (order-11 searcher, 2026-12-04): opening of 6, nine
# interior stages: three or four split weighted nodes at stage order 4, one weighted singleton node at stage
# order 5, with or without an unweighted first visit of the remaining node.
for op, sq, qs, u in (((1, 2, 3, 3, 3, 4), (4, 1, 1, 2, 2, 3, 3, 4, 5), (4, 4, 4, 4, 4, 4, 4, 5, 5), (0,)),
                      ((1, 2, 3, 3, 3, 4), (5, 1, 1, 2, 2, 3, 3, 4, 5), (4, 4, 4, 4, 4, 4, 4, 5, 5), (0,)),
                      ((1, 2, 3, 3, 3, 4), (1, 1, 2, 2, 3, 3, 4, 4, 5), (4, 4, 4, 4, 4, 4, 4, 4, 5), ()),
                      ((1, 2, 3, 3, 3, 3), (4, 1, 1, 2, 2, 3, 3, 4, 5), (4, 4, 4, 4, 4, 4, 4, 5, 5), (0,))):
    d = make("lob", 11, op, sq, qs, unweighted=u, qlast=5)
    add(d)
    d["cp_method"] = "incr"

# (k) 17 stages, layout of the 18-stage successes (i) with a 5-stage opening that keeps its order-4 stage
# (order-11 searcher, 2026-12-04): the 18-stage methods have a rigid prefix (c_7 = 0.3477650748 at the order-4
# opening stage in all four main-design methods), so drop an order-3 opening stage instead of the order-4 one.
for op in ((1, 2, 3, 3, 4), (1, 2, 2, 3, 4)):
    d = make("lob", 11, op, (4, 5, 1, 1, 2, 2, 3, 3, 4, 5), (4, 4, 4, 4, 4, 4, 4, 4, 5, 5), unweighted=(0, 1), qlast=5)
    add(d)
    d["cp_method"] = "incr"

# (l) triple clusters with stage-order-3 members (order-11 searcher, 2026-12-04). With three weighted stages at one
# node and weights (3, -3, 1) W, collinear defects E_k = k e satisfy sum_k w_k E_k = 0 and sum_k w_k E_k E_k^T = 0
# within the node (the "signed triple"), so members may have stage order 3. The relation is NOT imposed: free rows
# and free weight splits, as with the split pairs, where the solver found the coupled-defect structure itself.
for op, sq, qs in (((1, 2, 3, 3, 3), (4, 5, 1, 1, 1, 2, 2, 2, 3, 4, 5), (4, 4, 3, 3, 3, 3, 3, 3, 5, 5, 5)),   # 18, control
                   ((1, 2, 3, 3, 3, 4), (4, 5, 1, 1, 1, 2, 2, 3, 4, 5), (4, 4, 3, 3, 3, 4, 4, 5, 5, 5)),        # 18, control
                   ((1, 2, 3, 3), (4, 5, 1, 1, 1, 2, 2, 2, 3, 4, 5), (4, 4, 3, 3, 3, 3, 3, 3, 5, 5, 5)),         # 17
                   ((1, 2, 3, 3, 3), (4, 5, 1, 1, 1, 2, 2, 3, 4, 5), (4, 4, 3, 3, 3, 4, 4, 5, 5, 5)),           # 17
                   ((1, 2, 3, 3, 3), (4, 5, 1, 1, 2, 2, 3, 3, 4, 5), (4, 4, 3, 3, 3, 3, 3, 3, 5, 5))):          # 17, pairs at q 3
    d = make("lob", 11, op, sq, qs, unweighted=(0, 1), qlast=5)
    add(d)
    d["cp_method"] = "incr"

# (m) the one-parameter family of degree-10 rules with nodes 0, 1 and five interior nodes (order-11 searcher,
# 2026-12-04; FUTURE_TASKS 6): the interior nodes are the roots of P5 + lam P4, Pn monic orthogonal for the weight
# t(1 - t) on [0, 1]. lam = 0 is 7-point Lobatto; lam = lam_R = 5/22 makes the weight at 0 vanish (right Radau);
# lam = -5/22 makes the weight at 1 vanish (left Radau, excluded). Designs use lam = t lam_R with |t| < 1, so all
# seven weights are positive; stage 1 (c = 0) is weighted. Weights come from structured2.quad_weights
# (interpolatory); lam_nodes checks degree-10 exactness. Tag in names: "lam" + t in hundredths (m = minus).
def lam_nodes(t):
    from fractions import Fraction as Fr
    import numpy as np
    mom = lambda k: Fr(1, k + 2) - Fr(1, k + 3)

    def ip(p, q):
        return sum(a * b * mom(i + j) for i, a in enumerate(p) for j, b in enumerate(q))
    P = [[Fr(1)]]
    for n in range(1, 6):
        p = [Fr(0)] + P[-1]
        for q in P:
            f = ip(p, q) / ip(q, q)
            p = [a - f * (q[i] if i < len(q) else 0) for i, a in enumerate(p)]
        P.append(p)
    lam = Fr(5, 22) * Fr(t).limit_denominator(1000)
    poly = [float(a + lam * (P[4][i] if i < 5 else 0)) for i, a in enumerate(P[5])]
    x = np.sort(np.roots(poly[::-1]))
    assert np.all(np.abs(np.imag(x)) < 1e-12) and np.all(np.real(x) > 0) and np.all(np.real(x) < 1)
    x = np.real(x)
    for _ in range(3):                                               # Newton polish
        x = x - np.polyval(poly[::-1], x) / np.polyval(np.polyder(poly[::-1]), x)
    nodes = np.r_[0.0, x, 1.0]
    w = np.linalg.solve(np.vander(nodes, 7, increasing=True).T, 1.0 / np.arange(1, 8))
    assert max(abs(w @ nodes ** k - 1.0 / (k + 1)) for k in range(11)) < 1e-12, "degree-10 exactness"
    assert np.all(w > 0), w
    return list(x)


def make_lam(t, p, open_orders, seq, q, unweighted=(), qlast=None):
    qs = list(q) if not isinstance(q, int) else [q] * len(seq)
    assert p <= 11 and len(qs) == len(seq)
    inner = lam_nodes(t)
    s = 1 + len(open_orders) + len(seq) + 1
    nodes, orders, weighted = {}, {}, {1, s}
    for k, o in enumerate(open_orders):
        orders[2 + k] = o
    first = 2 + len(open_orders)
    for k, lab in enumerate(seq):
        nodes[first + k] = inner[lab - 1]
        orders[first + k] = qs[k]
        if k not in unweighted:
            weighted.add(first + k)
    nodes[s] = 1.0
    orders[s] = qlast if qlast is not None else max(qs)
    tag = ("m" if t < 0 else "") + f"{round(abs(t) * 100):03d}"
    name = (f"lam{tag}_{s}_p{p}_o{''.join(map(str, open_orders))}_q{''.join(map(str, qs))}_seq{''.join(map(str, seq))}"
            + (f"_u{''.join(map(str, unweighted))}" if unweighted else ""))
    return build(name, s, p, nodes, weighted, orders)


Q9 = (4, 4, 4, 4, 4, 4, 4, 4, 5, 5)
for t, op in ((0.5, (1, 2, 3, 3, 3, 4)), (-0.5, (1, 2, 3, 3, 3, 4)),                 # 18-stage controls
              (0.5, (1, 2, 2, 3, 4)), (-0.5, (1, 2, 2, 3, 4)), (0.25, (1, 2, 2, 3, 4)), (0.75, (1, 2, 2, 3, 4)),
              (0.5, (1, 2, 3, 3, 3)), (-0.5, (1, 2, 3, 3, 3))):
    d = make_lam(t, 11, op, (4, 5, 1, 1, 2, 2, 3, 3, 4, 5), Q9, unweighted=(0, 1), qlast=5)
    add(d)
    d["cp_method"] = "incr"

if __name__ == "__main__":
    for n, d in DESIGNS.items():
        print(n, "s =", len(d["node"]))
