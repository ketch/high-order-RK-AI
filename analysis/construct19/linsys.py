"""Constructor (2026-12-04): the lob19 order-11 system as a LINEAR system in the interior unknowns.

Notation (1-based stage numbers in comments, 0-based in code):
  s = 19; c = A 1; q_k = A c^(k-1) - c^k/k; d_n = (b o c^n)^T A - b o (1 - c^(n+1))/(n+1)  (row vectors).
  Clusters I = (I1, I2) = (12,13), (14,15), (9,16), (10,17), (11,18) (equal nodes); for a row vector y,
  'counterpoised' means y = 0 on columns 1..8, 19 and y_I2 = -y_I1; its cluster values are y_I1.
  Delta_I f = f_I1 - f_I2 for a column vector f (cluster difference of rows).
  Opening rows 2..8 are fixed by the parameters (c2, c3, c4 = 1.5 c3, c5..c8, a65, a87) through stage order
  (rows 2..8: 1,2,3,3,3,4,4) and a_i2 = 0 (i >= 4), a_i3 = 0 (i >= 7).
  v = q4[4..6] x a[4..6, 3] (cross product); interior rows i = 9..19 have (a_i4, a_i5, a_i6) = alpha_i v.
  u = (q5_7, q5_8) (rows 7, 8; must be collinear with (A q4)_{7,8} and (A^2 q3)_{7,8}).
Given the parameters P = (opening, b12, b14, x1 in R^5, z in R^5), the unknowns
  y = (a_i1, alpha_i, a_i7 .. a_i,i-1 for i = 9..19;  ga1, g, kappa_1..3)
enter the following equations affinely:
  Q   : q_k(i) = 0, k = 1..5, i = 9..19
  D0  : d_0,j = 0, j = 9..18
  D1  : d_1,j = x1t_j (j = 9..18), x1t = counterpoised vector with cluster values x1
  K1  : d_2,j = (h + g (c_j - c18)) x1t_j, j = 9..18, h = D_2(c18)/D_1(c18), D_n(t) = 1-t-(1-t^(n+1))/(n+1)
  K2  : (d_1 A)_j = ga1 (c_j - c18) x1t_j, j = 9..18, with d_1 A = sum_I x1_I Delta_I(row)   [d1 := x1t]
  W   : W = (d_1 o c) A = sum_I x1_I c_I Delta_I(row) is counterpoised (cluster sums, j interior) and <w, z> = 0
  D3  : cluster sums of d_3 = 0 and <x3, z> = 0
  Y6  : Delta_I q6 = kappa_1 z_I, Delta_I alpha = kappa_2 z_I, Delta_I (a_I7 u7 + a_I8 u8) = kappa_3 z_I
  D4  : sum_i b_i c_i^4 alpha_i = 0;  d_4,7 u7 + d_4,8 u8 = 0;  d_4 . c^5 = 0
The script builds the affine map y -> F(y) = M y - r numerically (mpmath) by evaluating F at 0 and unit vectors.
"""
import mpmath as mp

S = 19
CL = [(11, 12), (13, 14), (8, 15), (9, 16), (10, 17)]   # 0-based clusters (I1, I2)
NODE_LABEL = {8: 3, 9: 4, 10: 5, 11: 1, 12: 1, 13: 2, 14: 2, 15: 3, 16: 4, 17: 5, 18: 6}   # 0-based row -> Lobatto index


def lobatto7():
    r = mp.sqrt(15)
    xs = [mp.mpf(-1), -mp.sqrt((15 + 2 * r) / 33), -mp.sqrt((15 - 2 * r) / 33), mp.mpf(0),
          mp.sqrt((15 - 2 * r) / 33), mp.sqrt((15 + 2 * r) / 33), mp.mpf(1)]
    w = [mp.mpf(2) / (42 * mp.legendre(6, x) ** 2) for x in xs]
    return [(1 + x) / 2 for x in xs], [v / 2 for v in w]


def solve_small(M, r):
    return list(mp.lu_solve(mp.matrix(M), mp.matrix(r)))


def opening(par, F=mp):
    """Rows 1..8 of A from the opening parameters (mpmath). Returns A (19x19 list), c (list)."""
    th, _ = lobatto7()
    c = [mp.mpf(0)] * S
    c[1], c[2], c[4], c[5], c[6], c[7] = par["c2"], par["c3"], par["c5"], par["c6"], par["c7"], par["c8"]
    c[3] = mp.mpf(3) / 2 * c[2]
    for i, l in NODE_LABEL.items():
        c[i] = th[l]
    A = [[mp.mpf(0)] * S for _ in range(S)]
    A[1][0] = c[1]
    # row 3: a31, a32 (q1, q2)
    x = solve_small([[1, 1], [0, c[1]]], [c[2], c[2] ** 2 / 2]); A[2][0], A[2][1] = x
    # row 4: a41, a43 (q1, q2); q3 holds iff c4 = 1.5 c3
    x = solve_small([[1, 1], [0, c[2]]], [c[3], c[3] ** 2 / 2]); A[3][0], A[3][2] = x
    # row 5: a51, a53, a54
    x = solve_small([[1, 1, 1], [0, c[2], c[3]], [0, c[2] ** 2, c[3] ** 2]], [c[4], c[4] ** 2 / 2, c[4] ** 3 / 3])
    A[4][0], A[4][2], A[4][3] = x
    # row 6: a61, a63, a64 given a65
    a65 = par["a65"]; A[5][4] = a65
    x = solve_small([[1, 1, 1], [0, c[2], c[3]], [0, c[2] ** 2, c[3] ** 2]],
                    [c[5] - a65, c[5] ** 2 / 2 - a65 * c[4], c[5] ** 3 / 3 - a65 * c[4] ** 2])
    A[5][0], A[5][2], A[5][3] = x
    # row 7: a71, a74, a75, a76 (q1..q4)
    M = [[1, 1, 1, 1]] + [[0] + [c[j] ** (k - 1) for j in (3, 4, 5)] for k in (2, 3, 4)]
    x = solve_small(M, [c[6] ** k / k for k in (1, 2, 3, 4)]); A[6][0], A[6][3], A[6][4], A[6][5] = x
    # row 8: a81, a84, a85, a86 given a87
    a87 = par["a87"]; A[7][6] = a87
    x = solve_small(M, [c[7] ** k / k - a87 * c[6] ** (k - 1) for k in (1, 2, 3, 4)])
    A[7][0], A[7][3], A[7][4], A[7][5] = x
    return A, c


def qvec(A, c, k):
    return [sum(A[i][j] * c[j] ** (k - 1) for j in range(i)) - c[i] ** k / k for i in range(S)]


def Av(A, x):
    return [sum(A[i][j] * x[j] for j in range(i)) for i in range(S)]


class System:
    def __init__(self, par, b12, b14, x1, z, rows=None):
        self.th, self.w = lobatto7()
        A, c = opening(par)
        self.A0, self.c = A, c
        b = [mp.mpf(0)] * S
        b[0] = self.w[0]; b[11] = b12; b[12] = self.w[1] - b12; b[13] = b14; b[14] = self.w[2] - b14
        b[15], b[16], b[17], b[18] = self.w[3], self.w[4], self.w[5], self.w[6]
        self.b = b
        q4, q3 = qvec(A, c, 4), qvec(A, c, 3)
        X = [q4[j] for j in (3, 4, 5)]; Yv = [A[j][2] for j in (3, 4, 5)]
        self.v = [X[1] * Yv[2] - X[2] * Yv[1], X[2] * Yv[0] - X[0] * Yv[2], X[0] * Yv[1] - X[1] * Yv[0]]
        q5 = qvec(A, c, 5)
        self.u = (q5[6], q5[7])
        self.x1, self.z = list(x1), list(z)
        # unknown layout
        self.idx = []
        for i in range(8, S):
            self.idx.append(("a", i, 0)); self.idx.append(("al", i))
            for j in range(6, i):
                self.idx.append(("a", i, j))
        self.idx += [("ga1",), ("g",), ("k1",), ("k2",), ("k3",)]
        self.pos = {k: n for n, k in enumerate(self.idx)}

    def tableau(self, y):
        A = [row[:] for row in self.A0]
        al = {}
        for key, val in zip(self.idx, y):
            if key[0] == "a":
                A[key[1]][key[2]] = val
            elif key[0] == "al":
                al[key[1]] = val
                for m, j in enumerate((3, 4, 5)):
                    A[key[1]][j] = val * self.v[m]
        extra = {k[0]: v for k, v in zip(self.idx, y) if k[0] in ("ga1", "g", "k1", "k2", "k3")}
        return A, al, extra

    def F(self, y):
        A, al, ex = self.tableau(y)
        c, b, x1, z, u = self.c, self.b, self.x1, self.z, self.u
        out, names = [], []

        def E(val, name):
            out.append(val); names.append(name)
        for i in range(8, S):
            for k in range(1, 6):
                E(sum(A[i][j] * c[j] ** (k - 1) for j in range(i)) - c[i] ** k / k, f"Q{k}({i+1})")

        def d(n, j):
            return sum(b[i] * c[i] ** n * A[i][j] for i in range(j + 1, S)) - b[j] * (1 - c[j] ** (n + 1)) / (n + 1)
        x1t = [mp.mpf(0)] * S
        for (I1, I2), xv in zip(CL, x1):
            x1t[I1] = xv; x1t[I2] = -xv
        Dn = lambda n, t: 1 - t - (1 - t ** (n + 1)) / (n + 1)
        h = Dn(2, c[17]) / Dn(1, c[17])
        for j in range(8, 18):
            E(d(0, j), f"D0({j+1})")
        for j in range(8, 18):
            E(d(1, j) - x1t[j], f"D1({j+1})")
        for j in range(8, 18):
            E(d(2, j) - (h + ex["g"] * (c[j] - c[17])) * x1t[j], f"K1({j+1})")
        # d1 A with d1 := x1t
        d1A = [sum(x1t[i] * A[i][j] for i in range(j + 1, S)) for j in range(S)]
        for j in range(8, 18):
            E(d1A[j] - ex["ga1"] * (c[j] - c[17]) * x1t[j], f"K2({j+1})")
        W = [sum(x1t[i] * c[i] * A[i][j] for i in range(j + 1, S)) for j in range(S)]
        for (I1, I2) in CL:
            E(W[I1] + W[I2], f"Wsum({I1+1})")
        E(sum(z[m] * W[I1] for m, (I1, I2) in enumerate(CL)), "W.z")
        for (I1, I2) in CL:
            E(d(3, I1) + d(3, I2), f"D3sum({I1+1})")
        E(sum(z[m] * d(3, I1) for m, (I1, I2) in enumerate(CL)), "x3.z")
        q6 = qvec(A, c, 6)
        for m, (I1, I2) in enumerate(CL):
            E(q6[I1] - q6[I2] - ex["k1"] * z[m], f"Y6q({I1+1})")
            E(al[I1] - al[I2] - ex["k2"] * z[m], f"Y6al({I1+1})")
            E(A[I1][6] * u[0] + A[I1][7] * u[1] - A[I2][6] * u[0] - A[I2][7] * u[1] - ex["k3"] * z[m], f"Y6u({I1+1})")
        E(sum(b[i] * c[i] ** 4 * al[i] for i in range(8, S)), "beta4")
        E(d(4, 6) * u[0] + d(4, 7) * u[1], "d4.u")
        E(sum(d(4, j) * c[j] ** 5 for j in range(S)), "d4.c5")
        self.names = names
        return out

    def matrix(self):
        n = len(self.idx)
        F0 = self.F([mp.mpf(0)] * n)
        cols = []
        for k in range(n):
            e = [mp.mpf(0)] * n; e[k] = mp.mpf(1)
            Fk = self.F(e)
            cols.append([a - b0 for a, b0 in zip(Fk, F0)])
        M = mp.matrix(len(F0), n)
        for k in range(n):
            for r in range(len(F0)):
                M[r, k] = cols[k][r]
        return M, [-v for v in F0]


def params_from_point(path):
    """Read a point (rkjit layout); return (par, b12, b14, x1, z, y) with z from the Y6 vector (Delta q6)."""
    vals = [mp.mpf(l.split()[0]) for l in open(path) if l.strip() and not l.startswith("#")]
    A = [[mp.mpf(0)] * S for _ in range(S)]
    k = 0
    for i in range(S):
        for j in range(i):
            A[i][j] = vals[k]; k += 1
    b = vals[k:k + S]
    c = [sum(r) for r in A]
    par = {"c2": c[1], "c3": c[2], "c5": c[4], "c6": c[5], "c7": c[6], "c8": c[7], "a65": A[5][4], "a87": A[7][6]}
    d1 = [sum(b[i] * c[i] * A[i][j] for i in range(j + 1, S)) - b[j] * (1 - c[j] ** 2) / 2 for j in range(S)]
    x1 = [d1[I1] for I1, I2 in CL]
    q6 = qvec(A, c, 6)
    z = [q6[I1] - q6[I2] for I1, I2 in CL]
    nz = z[0]
    z = [v / nz for v in z]
    return par, b[11], b[13], x1, z, A, b
