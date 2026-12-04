"""Probe: size of the 'linear layer' of the lob19 design (certifier, 2026-12-04).

With the nodes c and weights b fixed, the following design equations are linear in the 171 entries of A:
  row sums A 1 = c; stage-order equations q_k(i) = 0 (k <= stage order of row i); the zero pattern
  a_i2 = 0 (i >= 4), a_i3 = 0 (i >= 7); D-defects d_n(j) = 0 (n <= 3, columns 1..8; n = 0 all columns;
  n = 4, columns 2..6); cluster sums of d_1, d_2, d_3 over the node clusters.
  (q_k, d_n as in structure.py.)
Reports the rank of this linear system, hence the number of A-unknowns left for the nonlinear equations.
Interior nodes and weights are snapped to the exact 7-point Lobatto values; b_2..b_11 = 0.
Usage: python3 linear_layer.py <point file>
"""
import sys
import numpy as np
import mpmath as mp
from structure import load, S

mp.mp.dps = 40
CL = [(12, 13), (14, 15), (9, 16), (10, 17), (11, 18)]
ORD = [0, 1, 2, 3, 3, 3, 4, 4] + [5] * 11          # stage order per row 1..19 (row 1: none)


def lobatto7():
    r = mp.sqrt(15)
    xs = [mp.mpf(-1), -mp.sqrt((15 + 2 * r) / 33), -mp.sqrt((15 - 2 * r) / 33), mp.mpf(0),
          mp.sqrt((15 - 2 * r) / 33), mp.sqrt((15 + 2 * r) / 33), mp.mpf(1)]
    w = [mp.mpf(2) / (42 * mp.legendre(6, x) ** 2) for x in xs]
    return [(1 + x) / 2 for x in xs], [wi / 2 for wi in w]


def main():
    A, b = load(sys.argv[1])
    c = [sum(r) for r in A]
    th, w = lobatto7()
    assert abs(sum(w) - 1) < 1e-30
    lab = {9: 3, 10: 4, 11: 5, 12: 1, 13: 1, 14: 2, 15: 2, 16: 3, 17: 4, 18: 5, 19: 6}
    for i, l in lab.items():
        assert abs(c[i - 1] - th[l]) < 1e-9, (i, c[i - 1], th[l])
        c[i - 1] = th[l]
    bb = [mp.mpf(0)] * S
    bb[0] = w[0]
    bb[11] = b[11]; bb[12] = w[1] - b[11]
    bb[13] = b[13]; bb[14] = w[2] - b[13]
    for i, l in ((16, 3), (17, 4), (18, 5), (19, 6)):
        bb[i - 1] = w[l]
    print("max |b - b_design| =", mp.nstr(max(abs(x - y) for x, y in zip(b, bb)), 3))
    b = bb
    idx = {(i, j): k for k, (i, j) in enumerate((i, j) for i in range(S) for j in range(i))}
    rows, rhs, names = [], [], []

    def eq(coef, r, name):
        row = np.zeros(len(idx), dtype=object)
        for (i, j), v in coef.items():
            row[idx[(i, j)]] += v
        rows.append(row); rhs.append(r); names.append(name)

    for i in range(1, S):
        for k in range(1, ORD[i] + 1):
            eq({(i, j): c[j] ** (k - 1) for j in range(i)}, c[i] ** k / k, f"q{k}({i+1})")
    for i in range(3, S):
        eq({(i, 1): 1}, 0, f"a{i+1},2")
    for i in range(6, S):
        eq({(i, 2): 1}, 0, f"a{i+1},3")

    def dcoef(n, j):
        return {(i, j): b[i] * c[i] ** n for i in range(j + 1, S)}, b[j] * (1 - c[j] ** (n + 1)) / (n + 1)

    for j in range(S - 1):
        co, r = dcoef(0, j); eq(co, r, f"d0({j+1})")
    for n in (1, 2, 3):
        for j in range(8):
            co, r = dcoef(n, j); eq(co, r, f"d{n}({j+1})")
        for cl in CL:
            co, r = {}, 0
            for m in cl:
                c1, r1 = dcoef(n, m - 1)
                for key, v in c1.items():
                    co[key] = co.get(key, 0) + v
                r += r1
            eq(co, r, f"d{n}sum{cl}")
    for j in range(1, 6):
        co, r = dcoef(4, j); eq(co, r, f"d4({j+1})")
    M = mp.matrix([[mp.mpf(x) for x in row] for row in rows])
    print("linear equations:", M.rows, "unknowns:", M.cols)
    x = mp.matrix([A[i][j] for (i, j) in idx])
    res = M * x - mp.matrix(rhs)
    print("max residual of the linear layer at the point:", mp.nstr(max(abs(v) for v in res), 3))
    sv = np.linalg.svd(np.array(M.tolist(), dtype=float), compute_uv=False)
    print("singular values (float64), smallest 30:", " ".join(f"{v:.1e}" for v in sv[-30:]))
    U, Sg, V = mp.svd_r(M)
    sg = sorted([Sg[k] for k in range(len(Sg))], reverse=True)
    r = sum(1 for v in sg if v > mp.mpf("1e-30"))
    print("numerical rank (sv > 1e-30):", r, "of", len(sg), "; around the gap:", " ".join(mp.nstr(v, 2) for v in sg[max(0, r - 8):r + 3]))
    print("A-unknowns left after the linear layer:", M.cols - r)


if __name__ == "__main__":
    main()
