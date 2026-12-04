"""Constructor (2026-12-04): the lob19 construction system as named equations in named variables.

Variables (all scalars):
  opening: c2 c3 c5 c6 c7 c8 a65 a87 (c4 = 1.5 c3; rows 2..8 from stage order, see linsys.opening)
  weights: b12 b14 (b13 = w1 - b12, b15 = w2 - b14; the other weights are the Lobatto weights or 0)
  interior: a{i}_1, al{i}, a{i}_{j} (7 <= j < i), rows i = 9..19 (1-based); (a_i4, a_i5, a_i6) = al_i v
  cluster data: x1_0..x1_4 (cluster values of d_1, order of linsys.CL), z0..z4 (Y6 direction),
  coefficients: g (K1), ga1 (K2), k1 k2 k3 (Y6)
Equations: those of linsys.System.F (Q, D0, D1, K1, K2, W, D3, Y6, D4) plus
  ZX0..ZX2 : sum_I z_I x1_I c_I^l = 0 (l = 0, 1, 2)
  COL1, COL2: collinearity of (q5, A q4, A^2 q3) on rows 7, 8 (2 x 2 determinants)
  ZN : z0 = 1 (normalization), X4 : x1_4 = -b18 D_1(c18)
Notation as in linsys.py.
"""
import mpmath as mp
from linsys import S, CL, NODE_LABEL, lobatto7, opening, qvec

INT_ROWS = range(8, S)
VARIANT = "base"   # "d4c": d_4 vanishes on columns 7, 8 (d_4 counterpoised), no collinearity, Y6 for a7 and a8 separately


def var_names():
    names = ["c2", "c3", "c5", "c6", "c7", "c8", "a65", "a87", "b12", "b14"]
    for i in INT_ROWS:
        names += [f"a{i+1}_1", f"al{i+1}"] + [f"a{i+1}_{j+1}" for j in range(6, i)]
    names += [f"x1_{m}" for m in range(5)] + [f"z{m}" for m in range(5)] + ["g", "ga1", "k1", "k2", "k3"]
    if VARIANT == "d4c":
        names.append("k4")
    return names


def from_point(A, b):
    """variable dict from a full tableau (mpmath), with x1, z, g, ga1, k from the point."""
    c = [sum(r) for r in A]
    V = {"c2": c[1], "c3": c[2], "c5": c[4], "c6": c[5], "c7": c[6], "c8": c[7], "a65": A[5][4], "a87": A[7][6],
         "b12": b[11], "b14": b[13]}
    q4 = qvec(A, c, 4)
    X = [q4[j] for j in (3, 4, 5)]; Y = [A[j][2] for j in (3, 4, 5)]
    v = [X[1] * Y[2] - X[2] * Y[1], X[2] * Y[0] - X[0] * Y[2], X[0] * Y[1] - X[1] * Y[0]]
    for i in INT_ROWS:
        V[f"a{i+1}_1"] = A[i][0]; V[f"al{i+1}"] = A[i][3] / v[0]
        for j in range(6, i):
            V[f"a{i+1}_{j+1}"] = A[i][j]
    d1 = [sum(b[i] * c[i] * A[i][j] for i in range(j + 1, S)) - b[j] * (1 - c[j] ** 2) / 2 for j in range(S)]
    for m, (I1, I2) in enumerate(CL):
        V[f"x1_{m}"] = d1[I1]
    q6 = qvec(A, c, 6)
    z = [q6[I1] - q6[I2] for I1, I2 in CL]
    for m in range(5):
        V[f"z{m}"] = z[m] / z[0]
    q5 = qvec(A, c, 5)
    u = (q5[6], q5[7])
    V["k1"] = z[0]
    V["k2"] = (A[11][3] - A[12][3]) / v[0] / (z[0] / z[0])
    V["k3"] = (A[11][6] - A[12][6]) * u[0] + (A[11][7] - A[12][7]) * u[1]
    # g, ga1 from components 17 (0-based 16)
    d = lambda n, j: sum(b[i] * c[i] ** n * A[i][j] for i in range(j + 1, S)) - b[j] * (1 - c[j] ** (n + 1)) / (n + 1)
    Dn = lambda n, t: 1 - t - (1 - t ** (n + 1)) / (n + 1)
    h = Dn(2, c[17]) / Dn(1, c[17])
    j = 16
    V["g"] = (d(2, j) / d1[j] - h) / (c[j] - c[17])
    d1A = sum(d1[i] * A[i][j] for i in range(j + 1, S))
    V["ga1"] = d1A / ((c[j] - c[17]) * d1[j])
    return V


class Full:
    def __init__(self):
        self.th, self.w = lobatto7()
        self.names = var_names()

    def build(self, V):
        par = {k: V[k] for k in ("c2", "c3", "c5", "c6", "c7", "c8", "a65", "a87")}
        A, c = opening(par)
        q4, q3 = qvec(A, c, 4), qvec(A, c, 3)
        X = [q4[j] for j in (3, 4, 5)]; Y = [A[j][2] for j in (3, 4, 5)]
        v = [X[1] * Y[2] - X[2] * Y[1], X[2] * Y[0] - X[0] * Y[2], X[0] * Y[1] - X[1] * Y[0]]
        al = {}
        for i in INT_ROWS:
            A[i][0] = V[f"a{i+1}_1"]; al[i] = V[f"al{i+1}"]
            for m, j in enumerate((3, 4, 5)):
                A[i][j] = al[i] * v[m]
            for j in range(6, i):
                A[i][j] = V[f"a{i+1}_{j+1}"]
        w = self.w
        b = [mp.mpf(0)] * S
        b[0] = w[0]; b[11] = V["b12"]; b[12] = w[1] - V["b12"]; b[13] = V["b14"]; b[14] = w[2] - V["b14"]
        b[15], b[16], b[17], b[18] = w[3], w[4], w[5], w[6]
        return A, b, c, al, v

    def F(self, V):
        A, b, c, al, v = self.build(V)
        x1 = [V[f"x1_{m}"] for m in range(5)]
        z = [V[f"z{m}"] for m in range(5)]
        out, names = [], []

        def E(val, name):
            out.append(val); names.append(name)
        for i in INT_ROWS:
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
            E(d(2, j) - (h + V["g"] * (c[j] - c[17])) * x1t[j], f"K1({j+1})")
        d1A = [sum(x1t[i] * A[i][j] for i in range(j + 1, S)) for j in range(S)]
        for j in range(8, 18):
            E(d1A[j] - V["ga1"] * (c[j] - c[17]) * x1t[j], f"K2({j+1})")
        W = [sum(x1t[i] * c[i] * A[i][j] for i in range(j + 1, S)) for j in range(S)]
        for (I1, I2) in CL:
            E(W[I1] + W[I2], f"Wsum({I1+1})")
        E(sum(z[m] * W[I1] for m, (I1, I2) in enumerate(CL)), "W.z")
        for (I1, I2) in CL:
            E(d(3, I1) + d(3, I2), f"D3sum({I1+1})")
        E(sum(z[m] * d(3, I1) for m, (I1, I2) in enumerate(CL)), "x3.z")
        q5 = qvec(A, c, 5)
        u = (q5[6], q5[7])
        q6 = qvec(A, c, 6)
        for m, (I1, I2) in enumerate(CL):
            E(q6[I1] - q6[I2] - V["k1"] * z[m], f"Y6q({I1+1})")
            E(al[I1] - al[I2] - V["k2"] * z[m], f"Y6al({I1+1})")
            if VARIANT == "d4c":
                E(A[I1][6] - A[I2][6] - V["k3"] * z[m], f"Y6a7({I1+1})")
                E(A[I1][7] - A[I2][7] - V["k4"] * z[m], f"Y6a8({I1+1})")
            else:
                E(A[I1][6] * u[0] + A[I1][7] * u[1] - A[I2][6] * u[0] - A[I2][7] * u[1] - V["k3"] * z[m], f"Y6u({I1+1})")
        E(sum(b[i] * c[i] ** 4 * al[i] for i in INT_ROWS), "beta4")
        if VARIANT == "d4c":
            E(d(4, 6), "d4_7"); E(d(4, 7), "d4_8")
        else:
            E(d(4, 6) * u[0] + d(4, 7) * u[1], "d4.u")
        E(sum(d(4, j) * c[j] ** 5 for j in range(S)), "d4.c5")
        for l in range(3):
            E(sum(z[m] * x1[m] * c[I1] ** l for m, (I1, I2) in enumerate(CL)), f"ZX{l}")
        q4, q3 = qvec(A, c, 4), qvec(A, c, 3)
        Aq4 = [sum(A[i][j] * q4[j] for j in range(i)) for i in range(S)]
        Aq3 = [sum(A[i][j] * q3[j] for j in range(i)) for i in range(S)]
        AAq3 = [sum(A[i][j] * Aq3[j] for j in range(i)) for i in range(S)]
        if VARIANT != "d4c":
            E(q5[6] * Aq4[7] - q5[7] * Aq4[6], "COL1")
            E(q5[6] * AAq3[7] - q5[7] * AAq3[6], "COL2")
        E(z[0] - 1, "ZN")
        E(x1[4] + b[17] * Dn(1, c[17]), "X4")
        self.eqnames = names
        return out

    def tableau(self, V):
        A, b, c, al, v = self.build(V)
        return A, b
