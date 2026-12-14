"""Check A of cgpt/order60, phase 1: the three stage engines of the construction, exact over Q.

Usage: python3 build60.py DATA_DIR OUT_DIR
DATA_DIR holds copies of cgpt/order60/open6.json and cgpt/order50/initial.json (read as data only).
Writes OUT_DIR/engines60.pkl: for each engine the nodes, degrees, functionals, valuation bounds and the exact
combinations g, m of every stage (all checked exactly here), and the grid counters.  Phase 2 (ring60.py)
adds the preparations, realizes all stages and assembles the endpoint.

Recipe (from cgpt/order60/README.md and its code, which was read, not run or imported):
 lower engine      nodes i/181 (grid), random.Random(3); 14 seed stages (open6.json); nine layers, threshold 7;
                   41 rows.  The lower preparations (phase 2) draw the next four grid nodes.
 upper engine      nodes from 61/181 on, Random(31); rows 1..48 stand for the 48 lower stages (marks 45..48:
                   delta rows, degree 14, valuation 15; stages 1..14: the 14 dense coefficient k-rows of the
                   lower predictor, degree 13, valuation 0; the others inert, degree 0); six layers (threshold 15)
                   and "extend" to 152 rows.
 correction engine Random(29), nodes i/181; seed initial.json (order 50); four layers; "extend" until the rows
                   of degree >= 28 have codimension 6 in P_28 (152 rows).
"""
import json
import pickle
import sys
import time
from pathlib import Path

from flint import fmpq as Q, fmpq_mat as Mat

from stages import Engine, Ji, dot, ev, extend, layer, mult, terminal

T0 = time.time()
D = Q(23, 25)


def log(*a):
    print(f"[{time.time() - T0:8.1f}s]", *a, flush=True)


class Grid(Engine):
    def __init__(self, seed, draw=0):
        super().__init__(seed)
        self.draw = draw

    def node(self):
        while True:
            self.draw += 1
            x = Q(self.draw, 181)
            if x not in self.nodes:
                return x


# ---------------------------------------------------------------- modular pivot choices

def check_engine(s, begin):
    for i in range(begin, len(s.nodes)):
        k, f, v = s.deg[i], s.fun[i], s.val[i]
        assert len(f) == k + 1 and 0 < v <= k + 1
        assert s.linear or 2 * v >= k + 1
        for w, target, thr in [(s.g[i], Ji(f), 0), (s.m[i], mult(f, s.nodes[i]), v)]:
            for j, _ in w:
                assert 0 <= j < i and s.deg[j] >= k - 1 and s.val[j] >= thr
            for h in range(k):
                assert sum((c * s.fun[j][h] for j, c in w), Q(0)) == target[h]


# ---------------------------------------------------------------- phase 1: the three stage engines, exact over Q

def dump_engine(s):
    S = lambda v: [str(t) for t in v]
    return {"nodes": S(s.nodes), "deg": list(s.deg), "fun": [S(f) for f in s.fun], "val": list(s.val),
            "g": [[(j, str(c)) for j, c in w] for w in s.g], "m": [[(j, str(c)) for j, c in w] for w in s.m],
            "draw": getattr(s, "draw", None), "linear": s.linear}


def lower_engine(data):
    s = Grid(3)
    seed = json.loads((data / "open6.json").read_text())["stages"]
    for o, x, f, v in seed[1:]:
        s.stage(Q(x), o, [Q(t) for t in f], v)
    for g in [(7, 8, 2), (8, 8, 1), (8, 9, 2), (8, 10, 3), (9, 11, 3), (9, 12, 4), (10, 13, 4), (11, 13, 4), (12, 13, 3)]:
        layer(s, *g, 7)
    assert len(s.nodes) == 41
    check_engine(s, 1)
    log("lower engine: 41 rows, predecessor identities exact")
    return s


def upper_engine(lower_nodes, mark_idx):
    """Second stage system; its rows 1..48 stand for the lower stages: marks -> delta rows (degree 14,
    valuation 15), stages 1..14 -> the 14 dense coefficient k-rows (degree 13), others inert (degree 0)."""
    s = Grid(31, 60)
    assert not set(range(1, 15)) & set(mark_idx)
    kinds = []
    for j in range(1, 49):
        x = lower_nodes[j]
        if j in mark_idx:
            s._append(x, 14, ev(x, 14), 15, [], []); kinds.append("delta")
        elif j <= 14:
            s._append(x, 13, [Q(int(i == j - 1)) for i in range(14)], 0, [], []); kinds.append("dense")
        else:
            s._append(x, 0, [Q(0)], 0, [], []); kinds.append("inert")
    for g in [(14, 14, 3), (14, 14, 1), (15, 15, 1), (15, 15, 2), (15, 16, 2), (15, 17, 3)]:
        layer(s, *g, 15)
    assert len(s.nodes) == 61
    extend(s, s.deg[-1], 28, 15, s.fun[-1], lambda: len(s.nodes) == 152)
    assert len(s.nodes) == 152
    check_engine(s, 49)
    log("upper engine: 152 rows, predecessor identities exact")
    return s, kinds


def correction_engine(data):
    s = Grid(29)
    s.linear = True
    for x, o, f, _ in json.loads((data / "initial.json").read_text())[1:]:
        s.stage(Q(x), o, [Q(t) for t in f], 0)
    for g in [(6, 6, 1), (6, 7, 2), (7, 7, 1), (7, 8, 2)]:
        layer(s, *g, 0)
    extend(s, s.deg[-1], 29, 0, s.fun[-1], lambda: 29 - s.space(28, 0)[1].rank() <= 6)
    assert len(s.nodes) == 152 and 29 - s.space(28, 0)[1].rank() == 6
    check_engine(s, 1)
    log("correction engine: 152 rows, degree-28 codimension 6, predecessor identities exact")
    return s


def main(data, out):
    lo = lower_engine(data)
    # the lower preparations draw four nodes from the lower grid; the stages 41..48 are the 4 preparations
    # (descending) and then the 4 evaluations at 1/31..4/31 (ascending), so the marks are 0, 45, 46, 47, 48
    prep_nodes = [lo.node() for _ in range(4)]
    lower_nodes = list(lo.nodes) + prep_nodes + [Q(i, 31) for i in range(1, 5)]
    up, kinds = upper_engine(lower_nodes, [45, 46, 47, 48])
    corr = correction_engine(data)
    rec = {"lower": dump_engine(lo), "lower_prep_nodes": [str(t) for t in prep_nodes],
           "upper": dump_engine(up), "kinds": kinds, "correction": dump_engine(corr)}
    with open(out / "engines60.pkl", "wb") as fh:
        pickle.dump(rec, fh)
    log("phase 1 done")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
