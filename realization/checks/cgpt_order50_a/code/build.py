"""Check A of cgpt/order50: build the 266-stage tableau exactly over Q with own code.

Usage: python3 build.py DATA_DIR OUT_DIR
DATA_DIR holds copies of cgpt/order50/dense5.json and initial.json (read as data only).
Writes OUT_DIR/checkpoint.pkl and prints the checks.

The predictor (124 stages, dense order 24) and the linear correction (128 stages) are built by
Lemma A (stages.py) and realized over Q; the dense output, the predictor adjusted to the 20 marks,
the F rows at the marks and the data of Theorem E (realization/nonlinear/build/NOTES.md) are computed
exactly and saved (correction in the normalization zt = 1).  The endpoint tableau is assembled from
this checkpoint by ring_assemble.py (F_p or balls), exact_rows.py and expand_all.py (over Q).
"""
import json
import pickle
import sys
import time
from math import factorial
from pathlib import Path

from flint import fmpq as Q, fmpq_mat as Mat

from stages import (Engine, Missing, Ji, Jpoly, dot, ev, extend, finish, layer, mult, nullbasis,
                    pipe_terminal, pmul, terminal)

T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:8.1f}s]", *a, flush=True)


D = Q(23, 25)            # scaling of the correction (d in the README)
E = 24                   # e = n = 24
CHAIN = 5                # I = n + 1 - g = 5
ZERO_NODES = [Q(3, 55)] + [Q(i, 997) for i in (933, 140, 447, 155, 298, 938)] + [Q(i, 991) for i in (1, 5, 9)]
EXTRA_MARKS = [Q(i, 83) for i in (4, 7, 10, 13)]


# ------------------------------------------------------------------ construction of the two parts

def build_predictor(data):
    s = Engine(3)
    st = json.loads((data / "dense5.json").read_text())["stages"]
    for o, x, f, v in st[1:]:
        s.stage(Q(x), o, [Q(t) for t in f], v)
    for grp in [(5, 5, 1), (5, 6, 2), (6, 7, 2), (6, 8, 3), (7, 9, 3), (8, 10, 3), (9, 10, 2), (9, 10, 3)]:
        layer(s, *grp, 6)
    finish(s, 10, 3, 6)
    assert len(s.nodes) == 33 and s.full(10, 0)
    for grp in [(11, 11, 3), (11, 12, 2), (12, 12, 2), (12, 13, 2), (12, 14, 3), (12, 15, 4),
                (13, 16, 4), (13, 17, 5), (14, 18, 5), (15, 19, 5), (16, 20, 5)]:
        layer(s, *grp, 12)
    assert len(s.nodes) == 73
    extend(s, 20, 23, 12, s.fun[-1], lambda: len(s.nodes) == 114)
    r22 = s.space(22, 12)[1].rank()
    r23 = s.space(23, 12)[1].rank()
    log("predictor: rows 114, ranks of valuation>=12 rows on degrees 22, 23:", r22, r23)
    assert len(s.nodes) == 114 and r22 == 21 and r23 == 15
    finish(s, 23, 5, 12)
    assert len(s.nodes) == 124
    log("predictor: 124 rows; marks (v>=25):", s.marks(24), [str(s.nodes[i]) for i in s.marks(24)])
    assert len(s.marks(24)) == 6
    return s


def build_correction(data, pool):
    s = Engine(29, linear=True)
    st = json.loads((data / "initial.json").read_text())
    for x, o, f, _flag in st[1:]:
        s.stage(Q(x), o, [Q(t) for t in f], 0)
    layer(s, 6, 6, 1, 0)
    layer(s, 6, 7, 2, 0)
    ok = pipe_terminal(s, s.front(), E, CHAIN, pool, D)
    end = len(s.nodes) - 1
    log("correction: pipeline done, front reached e:", ok, "terminal row index (0-based):", end)
    assert end == 124 and s.deg[end - CHAIN] == E
    # chain: rows end-5..end, multiplication predecessor of the last five is the previous row, coefficient 1
    expected = terminal(pool, D, E + CHAIN)
    for i in range(end, end - CHAIN - 1, -1):
        assert s.fun[i] == expected[:s.deg[i] + 1], i
        if i > end - CHAIN:
            assert s.deg[i] == E + 1 and s.m[i] == [(i - 1, Q(1))], i
            expected = mult(expected, s.nodes[i])
    for x in ZERO_NODES[-3:]:
        kernel = s.U(E - 1, 0)
        free = nullbasis([Jpoly(u) for u in kernel] + [pmul([-x, Q(1)], u) for u in kernel], E + 1)
        w = [Q(s.rng.randint(1, 907), 911) for _ in free]
        s.stage(x, E, [dot(w, [v[j] for v in free]) for j in range(E + 1)])
    assert len(s.nodes) == 128 and s.full(E, 0)
    return s, end


# ------------------------------------------------------------------ exact realization of the rows

def combo(weights, R, n):
    out = [Q(0)] * n
    for j, w in weights:
        for l, t in enumerate(R[j]):
            if t != 0:
                out[l] += w * t
    return out


def check_predecessors(s):
    """Exact check of the sparse identities that Lemma A needs, read back from the stored data."""
    for i in range(1, len(s.nodes)):
        k, f, v = s.deg[i], s.fun[i], s.val[i]
        assert len(f) == k + 1 and 0 < v <= k + 1
        if not s.linear:
            assert 2 * v >= k + 1
        for weights, target, thr in [(s.g[i], Ji(f), 0), (s.m[i], mult(f, s.nodes[i]), v)]:
            for j, w in weights:
                assert 0 <= j < i and s.deg[j] >= k - 1 and s.val[j] >= thr
            for h in range(k):
                assert sum((w * s.fun[j][h] for j, w in weights), Q(0)) == target[h]


def realize(s):
    """Lemma A in normalized coordinates.  For stage i with node x and combinations g, m of earlier
    good rows r_j (vectors over stages 0..j, r_j[j] = z_j):
      G = sum g_j r_j,  M' = sum m_j r_j,  m_l = M'_l / (x - c_l)  (M'_l = 0 required if c_l = x),
      z_i = f_i(1) + sum_l m_l,  a_i = (G + sum_l m_l a_l) / z_i,  r_i = (-m, z_i).
    Returns the tableau rows a_i (over stages < i), the good rows r_i and the z_i."""
    n = len(s.nodes)
    A, r, z = [[]], [[Q(1)]], [Q(1)]
    for i in range(1, n):
        x = s.nodes[i]
        G = combo(s.g[i], r, i)
        Mp = combo(s.m[i], r, i)
        m = []
        for l in range(i):
            if s.nodes[l] == x:
                assert Mp[l] == 0, (i, l)
                m.append(Q(0))
            else:
                m.append(Mp[l] / (x - s.nodes[l]))
        zi = s.fun[i][0] + sum(m, Q(0))
        assert zi != 0, ("z = 0 at stage", i)
        a = G[:]
        for l in range(i):
            if m[l] != 0:
                for q, t in enumerate(A[l]):
                    a[q] += m[l] * t
        a = [t / zi for t in a]
        A.append(a)
        z.append(zi)
        r.append([-t for t in m] + [zi])
        if not s.linear:
            assert all(r[i][l] == 0 or s.val[l] >= s.val[i] for l in range(i + 1)), i
        assert sum(a, Q(0)) == x, i
        if i % 10 == 0:
            bits = max([0] + [max(int(t.numerator).bit_length(), int(t.denominator).bit_length()) for t in a])
            log("  realize: stage", i, "max bits in row", bits)
    return A, r, z


def mat(rows, ncols):
    return Mat([list(r) + [Q(0)] * (ncols - len(r)) for r in rows])


def rows_of(M):
    return M.tolist()


def vand(xs, k):
    return Mat([[x ** i for i in range(k)] for x in xs])


# ------------------------------------------------------------------ main

def main(data, out):
    pred = build_predictor(data)
    check_predecessors(pred)
    log("predictor: predecessor identities hold exactly")
    A, good, zp = realize(pred)
    log("predictor: realized; all normalizations z nonzero")
    n0 = len(pred.nodes)                                     # 124
    for i in range(n0):
        assert sum(A[i], Q(0)) == pred.nodes[i]

    # dense output of order 24: 24 good rows of degree >= 23 whose functionals on P_23 are independent
    avail = [j for j in range(n0) if pred.deg[j] >= 23]
    height = lambda j: sum(int(t.numerator).bit_length() + int(t.denominator).bit_length() for t in pred.fun[j][:24])
    order = sorted(avail, key=height)
    P = 1000000007
    res = lambda t: int(t.numerator) * pow(int(t.denominator), -1, P) % P
    basis, chosen = [], []                                    # greedy selection mod P (the claim's choice)
    for j in order:
        v = [res(t) for t in pred.fun[j][:24]]
        for (pc, bv) in basis:
            if v[pc]:
                c = v[pc]
                v = [(a - c * b) % P for a, b in zip(v, bv)]
        pc = next((h for h in range(24) if v[h]), None)
        if pc is not None:
            inv = pow(v[pc], -1, P)
            basis.append((pc, [a * inv % P for a in v]))
            chosen.append(j)
        if len(chosen) == 24:
            break
    assert len(chosen) == 24
    F = Mat([pred.fun[j][:24] for j in chosen])
    assert F.det() != 0
    B = rows_of(F.inv() * mat([good[j] for j in chosen], n0))   # B[d]: k-row for coefficient of t^d of y'
    log("dense: 24 rows chosen (exact minor nonzero):", chosen)

    marks0 = pred.marks(24)
    pool = [pred.nodes[j] for j in marks0] + [1 - D * x for x in ZERO_NODES] + EXTRA_MARKS
    assert pool[0] == 0 and len(set(pool)) == len(pool) == 20
    idx = []
    for x in pool:
        j = next((j for j in marks0 if pred.nodes[j] == x), None)
        if j is None:
            j = len(A)
            row = [sum((x ** (d + 1) / (d + 1) * B[d][l] for d in range(24)), Q(0)) for l in range(n0)]
            A.append(row + [Q(0)] * (j - n0))
            assert sum(A[j], Q(0)) == x
        idx.append(j)
    n1 = len(A)
    assert n1 == 138
    log("predictor + evaluations:", n1, "stages")

    corr, end = build_correction(data, pool)
    check_predecessors(corr)
    log("correction: predecessor identities hold exactly")
    At, Rc, zc0 = realize(corr)                      # normalized linear system: zt = 1
    zt = [Q(1)] * len(At)
    n2 = len(corr.nodes)
    N = n1 + n2
    rho = Rc[end] + [Q(0)] * (n2 - end - 1)
    Hc = []
    for k in range(E + 1):
        w = corr.fit(E, 0, [Q(int(i == k)) for i in range(E + 1)])
        Hc.append(combo(w, Rc, n2))
    log("correction: realized; all normalizations z nonzero")

    # ---------------- Theorem E, written out over Q ----------------
    Vm = vand(pool, 20)
    Linv = Vm.inv()                                  # L_m(t) = sum_i Linv[i, m] t^i
    Ycoef = [[Q(0)] * N] + [[B[d][l] / (d + 1) for l in range(n0)] + [Q(0)] * (N - n0) for d in range(24)]
    Y = Mat(Ycoef)                                   # 25 x N, Y(t) - y0 = sum_i t^i Y[i]
    Pm = mat([A[j] for j in idx], N)
    gap = Pm - vand(pool, 25) * Y                    # U_m - Y(x_m), 20 x N
    Lpad = Mat([[Linv[i, m] for m in range(20)] for i in range(20)] + [[Q(0)] * 20 for _ in range(5)])
    Yadj = Y + Lpad * gap                            # Y + sum_m L_m (U_m - Y(x_m))
    Dc = Mat([[Yadj[i + 1, l] * (i + 1) for l in range(N)] for i in range(24)])
    Em = Mat([[Q(int(l == j)) for l in range(N)] for j in idx])
    Fm = Em - vand(pool, 24) * Dc                    # F(x_m) = k_m - Y'(x_m)
    # integral_0^1 (1-t)^k (J L_m)(t) dt and integral_0^1 L_m
    Wint = Mat([[Q(factorial(k) * factorial(j), factorial(k + j + 2)) for j in range(20)] for k in range(E + 1)]) * Linv
    Lint = Mat([[Q(1, j + 1) for j in range(20)]]) * Linv

    jr = lambda sp: n2 - 1 - sp                      # reversed stage sp <-> correction stage jr(sp)
    X = [1 - D * corr.nodes[jr(sp)] for sp in range(n2)]
    def pi(t):
        r = Q(1)
        for y in pool:
            r *= t - y
        return r
    zc, h3 = [], []
    for sp in range(n2):
        pv, r = pi(X[sp]), rho[jr(sp)]
        if pv == 0:
            assert r == 0, ("H3", sp)
            zc.append(Q(1)); h3.append(jr(sp) + 1)
        else:
            assert r != 0, ("H3", sp)
            zc.append(r / pv)
    log("H3 holds; zero entries of rho (one-based correction numbering):", sorted(h3))
    # checkpoint: everything the endpoint assembly needs, restricted to predictor columns
    Yb = [[Yadj[i, l] for l in range(n1)] for i in range(25)]
    Fb = [[Fm[m, l] for l in range(n1)] for m in range(20)]
    assert all(Yadj[i, l] == 0 for i in range(25) for l in range(n1, N))
    assert all(Fm[m, l] == 0 for m in range(20) for l in range(n1, N))
    S = lambda v: [str(t) for t in v]
    ck = {"n1": n1, "n2": n2, "A": [S(r) for r in A], "Yb": [S(r) for r in Yb], "Fb": [S(r) for r in Fb],
          "pool": S(pool), "idx": idx, "X": S(X), "zc": S(zc), "Hc": [S(r) for r in Hc],
          "At": [S(r) for r in At], "D": str(D), "E": E,
          "nodes": S(list(pred.nodes) + [x for x, j in zip(pool, idx) if j >= n0] + X)}
    with open(out / "checkpoint.pkl", "wb") as fh:
        pickle.dump(ck, fh)
    hY = max(max(int(t.numerator).bit_length(), int(t.denominator).bit_length()) for r in Yb + Fb for t in r)
    log("checkpoint written; max bits in Y_adj and F rows:", hY)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
