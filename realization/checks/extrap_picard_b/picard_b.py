#!/usr/bin/env python3
"""Check B, part (b): Picard iteration from the constant predictor with a fixed node set, b free; exact over Q.
Stage 1 = y0 (node 0). Level 1: Y_i = y0 + c_i h f(y0). Level k = 2..D-1: Y_i = y0 + h sum_j a_ij f(Y_j^[k-1]),
with a_ij = int_0^{c_i} l_j for the Lagrange basis l_j on {0, c_1, ..., c_m} (f at node 0 = f(stage 1)).
Prints, for each depth D, the largest order p <= D whose conditions (all trees, linear in b) are consistent over Q,
and checks that every stage abscissa lies in {0, c_1, ..., c_m}.
Usage: python3 picard_b.py DMAX NODES...   e.g. python3 picard_b.py 8 1 1/2,1 1/3,2/3,1 1/4,1/2,3/4,1
"""
import sys
from fractions import Fraction as F
import build_check as bc
import skel_search_b as ss


def lag_int(pts, x):
    """int_0^x l_j(t) dt, by solving the moment system sum_j w_j pts_j^k = x^(k+1)/(k+1) exactly"""
    n = len(pts)
    M = [[q ** k for q in pts] + [x ** (k + 1) / (k + 1)] for k in range(n)]
    for c in range(n):
        piv = next(i for i in range(c, n) if M[i][c] != 0)
        M[c], M[piv] = M[piv], M[c]
        pv = M[c][c]
        M[c] = [v / pv for v in M[c]]
        for i in range(n):
            if i != c and M[i][c] != 0:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[c])]
    return [M[i][n] for i in range(n)]


def tableau(c, D):
    m = len(c)
    pts = [F(0)] + c
    W = [lag_int(pts, ci) for ci in c]
    A = {}
    s = 1
    prev = None
    for k in range(1, D):
        cur = []
        for i in range(m):
            s += 1
            cur.append(s)
            if k == 1:
                A[(s, 1)] = c[i]
            else:
                if W[i][0] != 0:
                    A[(s, 1)] = W[i][0]
                for j in range(m):
                    if W[i][j + 1] != 0:
                        A[(s, prev[j])] = W[i][j + 1]
        prev = cur
    return s, A


def max_order(s, A, D, order, children, gamma):
    rows = {i: [] for i in range(1, s + 1)}
    for (i, j), v in A.items():
        rows[i].append((j, v))
    APhi, Phi = [], []
    for t in range(len(order)):
        if order[t] > D:
            break
        if not children[t]:
            ph = [F(1)] * (s + 1)
        else:
            ph = list(APhi[children[t][0]])
            for ch in children[t][1:]:
                ph = [x * y for x, y in zip(ph, APhi[ch])]
        Phi.append(ph)
        APhi.append([F(0)] + [sum(v * ph[j] for j, v in rows[i]) for i in range(1, s + 1)])
    best = 0
    for p in range(1, D + 1):
        idx = [t for t in range(len(Phi)) if order[t] <= p]
        M = [Phi[t][1:] for t in idx]
        Mg = [Phi[t][1:] + [F(1, gamma[t])] for t in idx]
        if ss.rank(M) == ss.rank(Mg):
            best = p
        else:
            break
    return best


def main():
    Dmax = int(sys.argv[1])
    order, children, gamma, start = bc.gen_trees(Dmax)
    for arg in sys.argv[2:]:
        c = [F(x) for x in arg.split(',')]
        out = []
        for D in range(2, Dmax + 1):
            s, A = tableau(c, D)
            cvec = {i: sum(v for (ii, j), v in A.items() if ii == i) for i in range(1, s + 1)}
            assert set(cvec.values()) <= set([F(0)] + c), 'abscissa outside the node set'
            out.append((D, s, max_order(s, A, D, order, children, gamma)))
        print(f'nodes {arg} (m = {len(c)}): ' + '; '.join(f'D={D}: s={s}, order {p}' for D, s, p in out), flush=True)


if __name__ == '__main__':
    main()
