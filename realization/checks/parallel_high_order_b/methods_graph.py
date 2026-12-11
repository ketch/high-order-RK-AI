"""Depth, width W(D), stage count and reducibility of the new exact methods (check B).
usage: python3 methods_graph.py [files...]   (default: the 11 files of the author's methods/ folder)
"""
import sys
import glob
import os
import json
from fractions import Fraction
from rkio import read_tableau
import graph
import gbs

CLAIMS = {  # from realization/parallel/high_order/NOTES.md, Section 5.1 table: (p, s, depth, [W(depth..depth+4)])
    's23_p10_d11': (10, 23, 11, [5, 3, 3, 3, 2]),
    's32_p12_d12': (12, 32, 12, [5, 4, 3, 3, 3]),
    's30_p12_d14': (12, 30, 14, [5, 4, 3, 3, 3]),
    's37_p13_d13': (13, 37, 13, [6, 5, 4, 3, 3]),
    's41_p14_d14': (14, 41, 14, [6, 5, 4, 3, 3]),
    's51_p15_d15': (15, 51, 15, [7, 6, 5, 4, 4]),
    's57_p16_d16': (16, 57, 16, [7, 6, 5, 4, 4]),
    's65_p17_d17': (17, 65, 17, [8, 7, 6, 5, 4]),
    's71_p18_d18': (18, 71, 18, [8, 7, 6, 5, 5]),
    's83_p19_d19': (19, 83, 19, [9, 8, 7, 6, 5]),
    's92_p20_d20': (20, 92, 20, [9, 8, 7, 6, 5]),
}


def analyze(A, b, name, claim=None, extra=4):
    s = len(b)
    dep = graph.deps_of(A, 0)
    live = graph.live_stages(A, b, 0)
    dead = [i + 1 for i in range(s) if not live[i]]
    empty = [i + 1 for i in range(1, s) if not dep[i]]
    rows = {}
    dup = []
    for i in range(s):
        key = tuple(A[i][:i])
        if key in rows:
            dup.append((rows[key] + 1, i + 1))
        rows.setdefault(key, i)
    _, ncls = graph.dj_classes(A)
    lev = graph.levels(dep)
    depth = 1 + max(lev)
    prof = [lev.count(L) for L in range(depth)]
    Ws = []
    for D in range(depth, depth + extra + 1):
        W, st, sch = graph.least_width(dep, D)
        Ws.append((D, W, st))
    out = dict(name=name, s=s, dead=dead, empty_rows=empty, duplicate_rows=dup, dj_classes=ncls, depth=depth,
               level_profile=prof, W=[(D, W, st) for D, W, st in Ws], nzeros_b=sum(1 for x in b if x == 0))
    if claim:
        p, sc, dc, wc = claim
        out['claim_ok'] = dict(stages=(s == sc), depth=(depth == dc), W=[W for _, W, _ in Ws] == wc)
        out['claim'] = claim
    return out


def main():
    files = sys.argv[1:] or sorted(glob.glob(os.path.join(os.path.dirname(__file__), '../../parallel/high_order/methods/*.txt')))
    # positive controls
    A, b = gbs.gbs_tableau([2, 4, 6, 8, 10, 12])
    print(json.dumps(analyze(A, b, 'control GBS(2..12)')))
    for f in files:
        name = os.path.basename(f).replace('_pipe_exact.txt', '')
        A, b = read_tableau(f)
        print(json.dumps(analyze(A, b, name, CLAIMS.get(name))), flush=True)


if __name__ == '__main__':
    main()
