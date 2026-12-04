"""Linear layer of the lob18 design (certifier18, 2026-12-04; adapted from analysis/certify19/linear_layer.py).

Notation: s = 18, c = A 1, q_k(i) = (A c^(k-1))_i - c_i^k / k (C-defects), d_n(j) = sum_i b_i c_i^n a_ij
- b_j (1 - c_j^(n+1)) / (n+1) (D-defects). Stage labels 1-based in names.
With c and b fixed, these design equations are linear in the 153 entries of A ("linear layer"):
  row sums A 1 = c; q_k(i) = 0 for k <= stage order of row i; zeros a_i2 = 0 (i >= 4), a_i3 = 0 (i >= 7 or 8);
  d_0 = 0 (all columns); d_n = 0 for n = 1..3 on columns 1..7 and on the cluster sums; d_4 = 0 on columns 2..6.
Reports: rank and nullity of the layer (A-unknowns left for the nonlinear order conditions); the rank of the
Jacobian of the 3047 order conditions restricted to the null space of the layer; and, for each parameter
p in (c_2..c_7, b_10, b_12, b_14), whether the layer stays consistent to first order when p moves
(if not, the layer itself constrains p).
Usage: python linear_layer18.py POINT [--o7 4]
"""
import sys
import numpy as np
import mpmath as mp

sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from rkfast import Evaluator  # noqa: E402

mp.mp.dps = 50
S = 18
M = S * (S - 1) // 2
CL = [(10, 11), (12, 13), (14, 15), (8, 16), (9, 17)]
LAB = {8: 4, 9: 5, 10: 1, 11: 1, 12: 2, 13: 2, 14: 3, 15: 3, 16: 4, 17: 5, 18: 6}
IL = [(i, j) for i in range(S) for j in range(i)]
IDX = {ij: k for k, ij in enumerate(IL)}


def lobatto7():
    r = mp.sqrt(15)
    xs = [mp.mpf(-1), -mp.sqrt((15 + 2 * r) / 33), -mp.sqrt((15 - 2 * r) / 33), mp.mpf(0),
          mp.sqrt((15 - 2 * r) / 33), mp.sqrt((15 + 2 * r) / 33), mp.mpf(1)]
    w = [mp.mpf(2) / (42 * mp.legendre(6, x) ** 2) for x in xs]
    return [(1 + x) / 2 for x in xs], [wi / 2 for wi in w]


def load(path):
    vals = [mp.mpf(l.split()[0]) for l in open(path) if l.strip() and not l.startswith("#")]
    assert len(vals) == M + S
    return vals


def layer(c, b, order, z3):
    """rows (dict (i,j)->coef), rhs, names of the linear layer; the d-rows' coefficients depend on b, c."""
    rows, rhs, names = [], [], []

    def eq(coef, r, name):
        rows.append(coef); rhs.append(r); names.append(name)

    for i in range(1, S):
        for k in range(1, order[i] + 1):
            eq({(i, j): c[j] ** (k - 1) for j in range(i)}, c[i] ** k / k, f"q{k}({i+1})")
    for i in range(3, S):
        eq({(i, 1): mp.mpf(1)}, mp.mpf(0), f"a{i+1},2")
    for i in range(z3, S):
        eq({(i, 2): mp.mpf(1)}, mp.mpf(0), f"a{i+1},3")

    def dcoef(n, j):
        return {(i, j): b[i] * c[i] ** n for i in range(j + 1, S)}, b[j] * (1 - c[j] ** (n + 1)) / (n + 1)

    for j in range(S - 1):
        co, r = dcoef(0, j); eq(co, r, f"d0({j+1})")
    for n in (1, 2, 3):
        for j in range(7):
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
    return rows, rhs, names


def dense(rows):
    Mx = mp.matrix(len(rows), M)
    for r, co in enumerate(rows):
        for key, v in co.items():
            Mx[r, IDX[key]] += v
    return Mx


def main():
    o7 = 4
    if "--o7" in sys.argv:
        o7 = int(sys.argv[sys.argv.index("--o7") + 1])
    order = [0, 1, 2, 3, 3, 3, o7] + [4] * 8 + [5] * 3
    z3 = 6 if o7 == 4 else 7          # a_i3 = 0 from row 7 (main) or row 8 (o123333)
    x = load(sys.argv[1])
    A = [[mp.mpf(0)] * S for _ in range(S)]
    for k, (i, j) in enumerate(IL):
        A[i][j] = x[k]
    b = x[M:]
    c = [sum(r) for r in A]
    th, w = lobatto7()
    for i, l in LAB.items():
        assert abs(c[i - 1] - th[l]) < 1e-9
    rows, rhs, names = layer(c, b, order, z3)
    Mx = dense(rows)
    xa = mp.matrix([A[i][j] for (i, j) in IL])
    res = Mx * xa - mp.matrix(rhs)
    print("layer equations:", Mx.rows, "unknowns:", M, "max residual at the point:",
          mp.nstr(max(abs(v) for v in res), 3), flush=True)
    U, Sg, V = mp.svd_r(Mx)
    sg = [Sg[k] for k in range(len(Sg))]
    r = sum(1 for v in sg if v > mp.mpf("1e-25"))
    print("rank", r, "nullity", M - r, "; singular values around the cut:",
          " ".join(mp.nstr(v, 2) for v in sg[max(0, r - 5):r + 3]), flush=True)
    # null space of the layer: rows r..M-1 of V (V is M x M here since Mx has >= M rows? handle both)
    Vt = V                                   # svd_r returns V with rows = right singular vectors
    nr = Vt.rows
    N = [[Vt[k, m] for m in range(M)] for k in range(r, nr)]
    if nr < M:
        print("warning: fewer rows than unknowns; null space from a full SVD of M^T M instead")
        H = Mx.T * Mx
        ev, Q = mp.eigsy(H)
        ordr = sorted(range(M), key=lambda k: abs(ev[k]))
        N = [[Q[m, k] for m in range(M)] for k in ordr[:M - r]]
    print("null-space dimension", len(N), flush=True)
    # order-condition Jacobian w.r.t. A restricted to the null space
    E = Evaluator(S, 11, dtype=object, one=mp.mpf(1))
    rr, J = E.residual_jacobian(np.array(x, dtype=object))
    print("max order residual at the point:", mp.nstr(max(abs(v) for v in rr), 3), flush=True)
    JN = mp.matrix(len(rr), len(N))
    for t in range(J.shape[0]):
        for k, nv in enumerate(N):
            JN[t, k] = sum(J[t, m] * nv[m] for m in range(M) if nv[m] != 0)
    s2 = mp.svd_r(JN, compute_uv=False)
    s2 = sorted([s2[k] for k in range(len(s2))], reverse=True)
    print("order Jacobian on the layer's null space: singular values", " ".join(mp.nstr(v, 2) for v in s2),
          flush=True)
    # first-order consistency of the layer when each parameter moves
    pars = [("c%d" % (i + 1), "c", i) for i in range(1, 7)] + [("b%d" % (i + 1), "b", i) for i in (9, 11, 13)]
    Mf = Mx
    for pname, kind, i in pars:
        h = mp.mpf(10) ** -20
        c2, b2 = list(c), list(b)
        if kind == "c":
            c2[i] += h
        else:
            b2[i] += h
            b2[i + 1] -= h
        rows2, rhs2, _ = layer(c2, b2, order, z3)
        M2 = dense(rows2)
        # need dA with M dA = (rhs2 - rhs)/h - (M2 - M) A / h; least-squares residual tells consistency
        g = (mp.matrix(rhs2) - mp.matrix(rhs)) / h - (M2 - Mf) * xa / h
        dA = mp.lu_solve(Mf.T * Mf + mp.eye(M) * mp.mpf(10) ** -40, Mf.T * g)
        incons = max(abs(v) for v in (Mf * dA - g))
        print(f"parameter {pname}: first-order inconsistency of the layer {mp.nstr(incons, 3)}", flush=True)


if __name__ == "__main__":
    main()
