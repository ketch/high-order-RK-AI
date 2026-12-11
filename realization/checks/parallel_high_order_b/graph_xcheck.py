"""Cross-check of the integer-program answers of graph.least_width with a second formulation
(cumulative 'done by step t' variables instead of 'at step t'), and an exhaustive check for
the small case W(D) at D = depth (where the bounds already agree, nothing to do).
usage: python3 graph_xcheck.py   (reads logs/methods_graph.jsonl)
"""
import json
import glob
import os
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
from rkio import read_tableau
import graph


def feasible2(dep, D, W):
    ES, LS = graph.windows(dep, D)
    s = len(dep)
    var = {}
    for i in range(1, s):
        for t in range(ES[i], LS[i]):          # y_{i,t} free for ES <= t < LS; y = 0 below ES, 1 from LS on
            var[(i, t)] = len(var)

    def Y(i, t):   # returns ('c', value) or ('v', index)
        if i == 0:
            return ('c', 1)                    # stage 1 done at step 0
        if t < ES[i]:
            return ('c', 0)
        if t >= LS[i]:
            return ('c', 1)
        return ('v', var[(i, t)])
    rows = []

    def add(terms, lo, hi):    # terms: list of (coef, Y-result)
        const = 0
        row = {}
        for c, y in terms:
            if y[0] == 'c':
                const += c * y[1]
            else:
                row[y[1]] = row.get(y[1], 0) + c
        rows.append((row, lo - const, hi - const))
    for i in range(1, s):
        for t in range(ES[i], LS[i]):
            add([(1, Y(i, t - 1)), (-1, Y(i, t))], -np.inf, 0)    # monotone
    for t in range(1, D):
        add([(1, Y(i, t)) for i in range(1, s)] + [(-1, Y(i, t - 1)) for i in range(1, s)], -np.inf, W)
    for i in range(1, s):
        for j in dep[i]:
            for t in range(ES[i], LS[i] + 1):
                add([(1, Y(i, t)), (-1, Y(j, t - 1))], -np.inf, 0)
    nv = len(var)
    M = lil_matrix((len(rows), max(nv, 1)))
    lo, hi = [], []
    for r, (row, l, h) in enumerate(rows):
        for k, v in row.items():
            M[r, k] = v
        lo.append(l)
        hi.append(h)
    # rows with no variables: check constants directly
    for row, l, h in rows:
        if not row and not (l <= 0 <= h):
            return False
    res = milp(c=np.zeros(max(nv, 1)), constraints=LinearConstraint(M.tocsr(), lo, hi),
               integrality=np.ones(max(nv, 1)), bounds=Bounds(0, 1), options={'time_limit': 600})
    if res.status == 0:
        return True
    if res.status == 2:
        return False
    return None


def main():
    mdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../parallel/high_order/methods')
    for line in open('logs/methods_graph.jsonl'):
        d = json.loads(line)
        if d['name'].startswith('control'):
            continue
        A, b = read_tableau(os.path.join(mdir, d['name'] + '_pipe_exact.txt'))
        dep = graph.deps_of(A, 0)
        for D, W, st in d['W']:
            f_hi = feasible2(dep, D, W)
            f_lo = feasible2(dep, D, W - 1) if W > 1 else False
            ok = (f_hi is True) and (f_lo is False)
            print(d['name'], 'D', D, 'W', W, st, 'formulation 2: W feasible', f_hi, '; W-1 feasible', f_lo,
                  'AGREE' if ok else 'DISAGREE', flush=True)


if __name__ == '__main__':
    main()
