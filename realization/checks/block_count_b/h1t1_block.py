"""Lemma D on the long block of realization/h1_t1 (ex/cc_2_8.json: nodes 0, 1, 1, 3, then a down stage at 3), exactly over Q.
Check B of block_count; own code.

Closure model of h1_lemmaIprime/NOTES.md Section 1: W = U_k(a) (x = 6), W1 = Q_1(W) = W + JW + tW = U_(k+1)(a), gap b = 3,
kappa = b - 1 = 2.  After the block of four new stages, U_k(b) = U = <w, g> (h1_t1 NOTES item 1), and by Proposition R the
four functionals span M_4 = v^perp in P = Q_1(U)^perp with v = class of J s2 (Section 4), so U_(k+1)(b) = Q_1(U) + <J s2>.
The json rows are coefficient lists with index i <-> t^(i+1) (checked: row 0 is w = t^2 - 14 t^3 + ...).
Computed: dims, U_(k+1)(b) cap W = U, the maps J, t on Q* = W/U = W1/U_(k+1)(b), J^2 = 0, tJ = Jt, eigenvalues of t,
rank J on each eigenspace, e (coefficient of t on U_(k+1)(b)), and Lemma D's bound.  Negative controls: the false
versions q <= kappa + e and q <= kappa + pairs.
Usage: python3 h1t1_block.py ../../h1_t1/ex/cc_2_8.json [nodes, default 0,1,1,3]
"""
import sys
import json
from fractions import Fraction
from collections import Counter
import numpy as np
import la

F = la.Qf()


def topoly(rows, L):
    M = F.zeros((len(rows), L))
    for i, r in enumerate(rows):
        for j, v in enumerate(r):
            M[i, j + 1] = Fraction(v)
    return M


def Jop(M):
    out = F.zeros(M.shape)
    for i in range(M.shape[1] - 1):
        out[:, i + 1] = M[:, i] / (i + 1)
    assert F.iszero(M[:, -1])
    return out


def Top(M):
    out = F.zeros(M.shape)
    out[:, 1:] = M[:, :-1]
    assert F.iszero(M[:, -1])
    return out


def main():
    path = sys.argv[1]
    rows = json.load(open(path))
    L = 14
    W = topoly(rows, L)
    if la.rank(F, W) != 6:
        raise RuntimeError("W not 6-dimensional")
    # w = t^2 - 14 t^3 + ...: check the index convention
    assert W[0, 1] == 0 and W[0, 2] != 0   # w has order r = 2
    U = W[:2]
    g_expected = Top(np.array([[Fraction(i) * W[0, i] for i in range(L)]], dtype=object)) if False else None
    # g = t w' - 2 w
    wp = F.zeros((1, L))
    for i in range(1, L):
        wp[0, i - 1] = i * W[0, i]
    g = Top(wp) - 2 * W[0:1]
    assert all(g[0, i] == W[1, i] for i in range(L)), "row 1 is not g = t w' - 2 w"
    W1 = la.basis(F, np.concatenate([W, Jop(W), Top(W)], axis=0))
    x, dW1 = 6, W1.shape[0]
    b = dW1 - x
    kappa = b - 1
    Q = la.basis(F, np.concatenate([U, Jop(U), Top(U)], axis=0))
    s2 = W[5:6]
    U1b = la.basis(F, np.concatenate([Q, Jop(s2)], axis=0))
    print(f"dim W = {x}, dim W1 = {dW1}, gap b = {b}, kappa = {kappa}, dim Q_1(U) = {Q.shape[0]}, dim U_(k+1)(b) = {U1b.shape[0]}")
    # U_(k+1)(b) inside W1; U_(k+1)(b) cap W = U
    assert la.rank(F, np.concatenate([W1, U1b])) == dW1
    inter = la.rank(F, W) + la.rank(F, U1b) - la.rank(F, np.concatenate([W, U1b]))
    print("dim (U_(k+1)(b) cap W) =", inter, "(U has dim 2; U inside both:", la.rank(F, np.concatenate([U1b, U])) == U1b.shape[0], ")")
    assert inter == 2 and la.rank(F, np.concatenate([U1b, U])) == U1b.shape[0]
    q = x - 2
    assert dW1 - U1b.shape[0] == q
    Ub = W[2:6]          # complement of U in W
    M = np.concatenate([Ub, U1b], axis=0)
    assert la.rank(F, M) == dW1
    Xj = la.solve_rows(F, M, Jop(Ub))[:, :q]
    Xt = la.solve_rows(F, M, Top(Ub))[:, :q]
    print("J^2 = 0 on Q*:", F.iszero(Xj.dot(Xj)), "; tJ = Jt:", F.iszero(Xj.dot(Xt) - Xt.dot(Xj)))
    # eigenvalues of t: try the nodes 0, 1, 3 and report kernel dimensions
    dims = {}
    nodes = [Fraction(v) for v in (sys.argv[2].split(',') if len(sys.argv) > 2 else ['0', '1', '1', '3'])]
    for cval in sorted(set(nodes)):
        Kc = la.left_kernel(F, Xt - F.eye(q) * cval)
        rk = la.rank(F, Kc.dot(Xj)) if Kc.shape[0] else 0
        dims[cval] = (Kc.shape[0], rk)
    print("eigenvalue: (dim eigenspace, rank J on it):", dims, " sum of dims =", sum(v[0] for v in dims.values()))
    rkJ = la.rank(F, Xj)
    e = 1 if F.iszero(U1b[:, 1]) else 0
    mult = Counter(nodes)
    assert all(dims[c][0] == m for c, m in mult.items()), "eigenvalue multiplicities differ from the nodes"
    pairs = sum(m // 2 for m in mult.values())
    print(f"q = {q}, rank J = {rkJ}, dim ker J = {q - rkJ}, e = {e}, pairs = {pairs}")
    print(f"Lemma D: q = {q} <= kappa + e + pairs = {kappa + e + pairs}: {q <= kappa + e + pairs}")
    print(f"dim ker J <= kappa + e: {q - rkJ <= kappa + e}")
    print(f"negative control, false version q <= kappa + e: {q <= kappa + e}")
    print(f"negative control, false version q <= kappa + pairs (no e): {q <= kappa + pairs}")
    # down stage: U_(k+1) after the down stage = Q_1(U) (dim 4); the down functional vanishes on U_(k+1)(b)... only reported
    print("after the down stage U_(k+1) would be Q_1(U), dim", Q.shape[0])


if __name__ == '__main__':
    main()
