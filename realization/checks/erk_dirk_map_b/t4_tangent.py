"""Task 4: tangent-space dimension of the caterpillar order-condition variety at a stored method, and the number of
independent second-order obstructions; ALL words are enumerated (no random products).

Conditions: f_w = b w(A, C) 1 - <w(J,t)1> for every word w in {A, C} of length <= p-1 (including the empty word),
C = diag(A 1). Unknowns: free entries of A (ERK: j < i; DIRK: j <= i except a_11) and b. Options:
  keepO     a_nn fixed at 0 and the equation c_n - 1 = 0 added;
  fixzeros  every diagonal entry that is 0 in the file is fixed at 0 (explicit stages stay explicit).
Jacobian rows (one per word, exact forward-mode derivatives in 800-bit fixed point) are compressed by a random
integer matrix with K = N + 30 rows (rank is preserved with probability 1); the rank is found by pivoted Gram-Schmidt
in mpmath (gap printed). Second order: for an orthonormal kernel basis v_1..v_m, the second derivatives
f_w''(v_a, v_b) are computed for every word by forward propagation of second-order duals, compressed by the same
matrix, projected onto the complement of the column space of J; their rank is the number of independent quadratic
conditions on the kernel (0 if the variety is smooth to second order there).
Structure test: the kernel is split as K0 (kernel vectors with zero components along the diagonal entries that are
0 in the file) plus one vector per such entry; the norms of the projected blocks (K0,K0), (K0,X), (X,X) are printed.

Usage: python3 t4_tangent.py NAME P [keepO] [fixzeros] [nosecond]
NAME: zhang (exact export), or a key of rkb.ERK / rkb.DIRK."""
import sys, os, time
from fractions import Fraction
import numpy as np
import mpmath as mp
sys.path.insert(0, os.path.dirname(__file__))
import rkb

PB = 800
SC = 1 << PB
mp.mp.dps = 260


def fx(x):
    return int(mp.nint(x * SC))


def fxarr(a):
    return np.array([fx(x) for x in a], dtype=object)


def main():
    name, p = sys.argv[1], int(sys.argv[2])
    opts = set(sys.argv[3:])
    keepO, fixz, second = "keepO" in opts, "fixzeros" in opts, "nosecond" not in opts
    t0 = time.time()
    if name == "zhang":
        A, b, *_ = rkb.zhang_exact()
    elif name == "rk4":
        h = mp.mpf(1) / 2
        A = np.array([[mp.mpf(x) for x in row] for row in [[0, 0, 0, 0], [h, 0, 0, 0], [0, h, 0, 0], [0, 0, 1, 0]]], dtype=object)
        b = np.array([mp.mpf(x) / 6 for x in [1, 2, 2, 1]], dtype=object)
    else:
        A, b = rkb.read_method(rkb.ERK.get(name) or rkb.DIRK[name])
    n = len(b)
    explicit = all(A[i, i] == 0 for i in range(n))
    zero_diag = [i for i in range(n) if A[i, i] == 0]
    # unknowns
    U = []
    for i in range(n):
        for j in range(i + 1):
            if j == i:
                if explicit or i == 0:
                    continue
                if keepO and i == n - 1:
                    continue
                if fixz and i in zero_diag:
                    continue
            U.append(("a", i, j))
    for i in range(n):
        U.append(("b", i))
    N = len(U)
    xd = [u for u, t in enumerate(U) if t[0] == "a" and t[1] == t[2] and t[1] in zero_diag]   # free zero-diagonal unknowns
    print("%s: n=%d p=%d %s keepO=%s fixzeros=%s; unknowns N=%d; free diagonal unknowns that are 0 at the point: stages %s" % (
        name, n, p, "ERK" if explicit else "DIRK", keepO, fixz, N, [U[u][1] + 1 for u in xd]))
    Af = np.array([[fx(A[i, j]) for j in range(n)] for i in range(n)], dtype=object)
    bf = fxarr(b)
    cf = np.array([sum(Af[i]) for i in range(n)], dtype=object)
    one = np.array([SC] * n, dtype=object)
    K = N + 30
    rng = np.random.default_rng(12345)

    # ---- first pass: Jacobian ----
    colA = {}   # unknown index -> (k, j) for A-entries
    for u, t in enumerate(U):
        if t[0] == "a":
            colA[u] = (t[1], t[2])
    S = np.zeros((K, N), dtype=object)
    S[:] = 0
    stats = {"words": 0, "maxdef": Fraction(0), "maxdef_f": 0.0}

    def exact_int(poly):          # integral over [0,1] of polynomial (list of Fractions)
        return sum(c / (j + 1) for j, c in enumerate(poly))

    def applyJ(poly):
        return [Fraction(0)] + [c / (j + 1) for j, c in enumerate(poly)]

    def applyT(poly):
        return [Fraction(0)] + list(poly)

    def dX_R0(letter, R0):
        """n x N matrix: derivative of (X R0) w.r.t. each unknown (only the X-dependence)."""
        M = np.zeros((n, N), dtype=object)
        M[:] = 0
        for u, (k, j) in colA.items():
            M[k, u] = R0[j] if letter == "A" else R0[k]
        return M

    def visit1(R0, Rj, poly, depth):
        # condition for the current word
        val = sum((bf * R0)) >> PB
        ex = exact_int(poly)
        d = abs(Fraction(val, SC) - ex)
        stats["words"] += 1
        if d > stats["maxdef"]:
            stats["maxdef"] = d
        g = (bf.dot(Rj)) >> PB
        for u, t in enumerate(U):
            if t[0] == "b":
                g[u] = g[u] + R0[t[1]]
        r = np.array([int(x) for x in rng.integers(-2 ** 30, 2 ** 30, size=K)], dtype=object)
        S[:, :] = S + np.multiply.outer(r, g)
        if depth == p - 1:
            return
        # child A
        R0a = (Af.dot(R0)) >> PB
        Rja = ((Af.dot(Rj)) >> PB) + dX_R0("A", R0)
        visit1(R0a, Rja, applyJ(poly), depth + 1)
        R0c = (cf * R0) >> PB
        Rjc = ((cf[:, None] * Rj) >> PB) + dX_R0("C", R0)
        visit1(R0c, Rjc, applyT(poly), depth + 1)

    Rj0 = np.zeros((n, N), dtype=object)
    Rj0[:] = 0
    visit1(one.copy(), Rj0, [Fraction(1)], 0)
    print("words: %d (expected %d); max caterpillar defect at the stored point: %s; time %.0f s" % (
        stats["words"], 2 ** p - 1, mp.nstr(mp.mpf(stats["maxdef"].numerator) / stats["maxdef"].denominator, 3), time.time() - t0))
    sys.stdout.flush()
    rows = [np.array([mp.mpf(x) / SC for x in S[k]], dtype=object) for k in range(K)]
    if keepO:
        e = np.array([mp.mpf(0)] * N, dtype=object)
        for u, t in enumerate(U):
            if t[0] == "a" and t[1] == n - 1:
                e[u] = mp.mpf(1)
        rows.append(e)
    rows = [r / rkb.nrm(r) for r in rows]
    TOL = mp.mpf(10) ** -50
    RB = []
    _, acc, rej = rkb.pivoted_gs(RB, rows, TOL)
    rank = len(RB)
    print("rank J = %d, tangent dimension = N - rank = %d; smallest accepted pivot %s, largest rejected %s; time %.0f s" % (
        rank, N - rank, rkb.fmt(acc), rkb.fmt(rej), time.time() - t0))
    sys.stdout.flush()
    if not second:
        return
    # kernel: orthonormal complement of the row space; adapted to the zero-diagonal coordinates
    eye = []
    for u in range(N):
        e = np.array([mp.mpf(0)] * N, dtype=object)
        e[u] = mp.mpf(1)
        eye.append(e)
    tmp = list(RB)
    ker, ka, kr = rkb.pivoted_gs(tmp, eye, mp.mpf(10) ** -30)
    m = len(ker)
    assert m == N - rank, (m, N - rank)
    if "savekernel" in opts:
        import pickle
        fn = "logs/kernel_%s_%s.pkl" % (name, "_".join(sorted(o for o in opts if o != "savekernel")) or "plain")
        pickle.dump({"U": U, "ker": [[str(x) for x in v] for v in ker]}, open(fn, "wb"))
        print("kernel saved to", fn)
        return
    # adapted basis: K0 = kernel vectors with zero xd-components; X = complement
    if xd:
        Mx = mp.matrix([[v[u] for v in ker] for u in xd])        # |xd| x m
        # K0 = null space of Mx (in kernel coordinates)
        rowsx = [np.array([Mx[i, j] for j in range(m)], dtype=object) for i in range(len(xd))]
        RX = []
        rkb.pivoted_gs(RX, rowsx, mp.mpf(10) ** -30)
        eyem = []
        for j in range(m):
            e = np.array([mp.mpf(0)] * m, dtype=object)
            e[j] = mp.mpf(1)
            eyem.append(e)
        tmp2 = list(RX)
        k0c, _, _ = rkb.pivoted_gs(tmp2, eyem, mp.mpf(10) ** -30)
        K0 = [sum((cvec[j] * ker[j] for j in range(m)), np.array([mp.mpf(0)] * N, dtype=object)) for cvec in k0c]
        # X directions: for each xd coordinate, the kernel vector with that component 1, others 0, orthogonal to K0
        if len(RX) < len(xd):
            print("NOTE: the zero-diagonal entries move in only %d independent ways to first order (of %d)" % (len(RX), len(xd)))
        Mrx = mp.matrix([[rkb.dot(np.array([Mx[i, j] for j in range(m)], dtype=object), RX[t]) for t in range(len(RX))] for i in range(len(xd))])
        Xd = []
        if len(RX) == len(xd):
            Minv = mp.inverse(Mrx)
            for i in range(len(xd)):
                coef = [Minv[t, i] for t in range(len(RX))]
                cvec = sum((coef[t] * RX[t] for t in range(len(RX))), np.array([mp.mpf(0)] * m, dtype=object))
                Xd.append(sum((cvec[j] * ker[j] for j in range(m)), np.array([mp.mpf(0)] * N, dtype=object)))
        else:
            for t in range(len(RX)):
                Xd.append(sum((RX[t][j] * ker[j] for j in range(m)), np.array([mp.mpf(0)] * N, dtype=object)))
        basis = K0 + Xd
        nK0 = len(K0)
        print("kernel dim %d = dim K0 (zero-diagonal entries kept 0) %d + %d directions moving them; components of the X directions on the zero-diagonal unknowns:" % (m, nK0, len(Xd)))
        for v in Xd:
            print("   ", [mp.nstr(v[u], 3) for u in xd])
    else:
        basis, nK0 = ker, m
    m = len(basis)
    # ---- second pass ----
    rng2 = np.random.default_rng(12345)
    pairs = [(a, c) for a in range(m) for c in range(a, m)]
    P2 = len(pairs)
    V = [np.array([fx(x) for x in v], dtype=object) for v in basis]
    dA = []
    db = []
    for v in V:
        M = np.zeros((n, n), dtype=object)
        M[:] = 0
        bb = np.array([0] * n, dtype=object)
        for u, t in enumerate(U):
            if t[0] == "a":
                M[t[1], t[2]] = v[u]
            else:
                bb[t[1]] = v[u]
        dA.append(M)
        db.append(bb)
    dc = [np.array([sum(M[i]) for i in range(n)], dtype=object) for M in dA]
    Sq = np.zeros((K, P2), dtype=object)
    Sq[:] = 0
    ia = [a for a, c in pairs]
    ic = [c for a, c in pairs]

    recorded = {}
    want = {"", "A", "C", "AC", "CA" * ((p - 1) // 2), "A" * (p - 1), "C" * (p - 1), ("AC" * p)[:p - 1], ("ACC" * p)[:p - 2]}

    def visit2(R0, R1, R2, depth, word=""):
        # R1: n x m ; R2: n x P2
        q = np.array([0] * P2, dtype=object)
        bR2 = (bf.dot(R2)) >> PB
        dbR1 = np.array([[(db[a].dot(R1[:, c])) >> PB for c in range(m)] for a in range(m)], dtype=object)
        for t, (a, c) in enumerate(pairs):
            q[t] = bR2[t] + dbR1[a, c] + dbR1[c, a]
        if word in want:
            recorded[word] = q.copy()
        r = np.array([int(x) for x in rng2.integers(-2 ** 30, 2 ** 30, size=K)], dtype=object)
        Sq[:, :] = Sq + np.multiply.outer(r, q)
        if depth == p - 1:
            return
        for letter in "AC":
            if letter == "A":
                R0n = (Af.dot(R0)) >> PB
                R1n = ((Af.dot(R1)) >> PB) + np.array([(dA[a].dot(R0)) >> PB for a in range(m)], dtype=object).T
                T = [(dA[a].dot(R1)) >> PB for a in range(m)]          # T[a][:, c] = dA_a R1_c
                R2n = (Af.dot(R2)) >> PB
            else:
                R0n = (cf * R0) >> PB
                R1n = ((cf[:, None] * R1) >> PB) + np.array([(dc[a] * R0) >> PB for a in range(m)], dtype=object).T
                T = [(dc[a][:, None] * R1) >> PB for a in range(m)]
                R2n = (cf[:, None] * R2) >> PB
            add = np.empty((n, P2), dtype=object)
            for t, (a, c) in enumerate(pairs):
                add[:, t] = T[a][:, c] + T[c][:, a]
            visit2(R0n, R1n, R2n + add, depth + 1, letter + word)

    R1z = np.zeros((n, m), dtype=object)
    R1z[:] = 0
    R2z = np.zeros((n, P2), dtype=object)
    R2z[:] = 0
    visit2(one.copy(), R1z, R2z, 0)
    print("second pass done; time %.0f s" % (time.time() - t0))
    # finite-difference check of f_w''(v_a, v_c) for the recorded words (word letters act right to left on 1)
    def fword(word, Ax, bx):
        cx = Ax.dot(np.array([mp.mpf(1)] * n, dtype=object))
        y = np.array([mp.mpf(1)] * n, dtype=object)
        for letter in reversed(word):
            y = Ax.dot(y) if letter == "A" else cx * y
        return rkb.dot(bx, y)
    def point(v, h):
        Ax = A.copy()
        bx = b.copy()
        for u, t in enumerate(U):
            if t[0] == "a":
                Ax[t[1], t[2]] = Ax[t[1], t[2]] + h * v[u]
            else:
                bx[t[1]] = bx[t[1]] + h * v[u]
        return Ax, bx
    h = mp.mpf(10) ** -40
    worst = mp.mpf(0)
    for word, q in recorded.items():
        for t in [0, len(pairs) // 2, len(pairs) - 1]:
            a, c = pairs[t]
            vp, vm = basis[a] + basis[c], basis[a] - basis[c]
            fd = (fword(word, *point(vp, h)) - fword(word, *point(vm, h)) - fword(word, *point(vm, -h)) + fword(word, *point(vp, -h))) / (4 * h * h)
            err = abs(fd - mp.mpf(q[t]) / SC) / max(mp.mpf(1), abs(fd))
            worst = max(worst, err)
    print("finite-difference check of second derivatives (%d words x 3 pairs, h = 1e-40): largest relative error %s" % (len(recorded), rkb.fmt(worst)))
    # columns: compressed J columns (with the keepO row) and compressed second derivatives (keepO row: 0)
    Jcols = []
    scale = [rkb.nrm(np.array([mp.mpf(x) / SC for x in S[k]], dtype=object)) for k in range(K)]
    def colvec(Mat, j, extra):
        v = [mp.mpf(Mat[k, j]) / SC / scale[k] for k in range(K)]
        if keepO:
            v.append(extra)
        return np.array(v, dtype=object)
    for u in range(N):
        Jcols.append(colvec(S, u, mp.mpf(1) if (keepO and U[u][0] == "a" and U[u][1] == n - 1) else mp.mpf(0)))
    CB = []
    _, ca, cr = rkb.pivoted_gs(CB, Jcols, mp.mpf(10) ** -50 * max(rkb.nrm(c) for c in Jcols))
    print("column rank of J (same compression) = %d (row rank %d); smallest accepted %s, largest rejected %s" % (len(CB), rank, rkb.fmt(ca), rkb.fmt(cr)))
    Q = [colvec(Sq, t, mp.mpf(0)) for t in range(P2)]
    Qp = []
    for v in Q:
        for _ in range(2):
            for q0 in CB:
                v = v - rkb.dot(q0, v) * q0
        Qp.append(v)
    qn = [rkb.nrm(v) for v in Qp]
    big = max(rkb.nrm(v) for v in Q)          # scale: largest unprojected second derivative
    print("largest unprojected second-derivative column %s; largest projected %s" % (rkb.fmt(big), rkb.fmt(max(qn))))
    QB = []
    _, qa, qr = rkb.pivoted_gs(QB, Qp, mp.mpf(10) ** -40 * big)
    print("number of independent second-order conditions on the kernel: %d (tolerance 1e-40 x %s; smallest accepted %s, largest rejected %s)" % (
        len(QB), rkb.fmt(big), rkb.fmt(qa), rkb.fmt(qr)))
    if xd:
        blk = {"K0K0": [], "K0X": [], "XX_diag": [], "XX_off": []}
        for t, (a, c) in enumerate(pairs):
            key = "K0K0" if c < nK0 else ("K0X" if a < nK0 else ("XX_diag" if a == c else "XX_off"))
            blk[key].append(qn[t])
        for key, vals in blk.items():
            print("  block %-8s: %3d pairs, largest projected norm %s" % (key, len(vals), rkb.fmt(max(vals) if vals else None)))
        # rank of the XX diagonal block alone
        idx = [t for t, (a, c) in enumerate(pairs) if a >= nK0 and a == c]
        QD = []
        _, da, dr = rkb.pivoted_gs(QD, [Qp[t] for t in idx], mp.mpf(10) ** -40 * big)
        print("  rank of the projected (X,X) diagonal terms f''(x_i, x_i): %d of %d; smallest accepted %s, largest rejected %s" % (
            len(QD), len(idx), rkb.fmt(da), rkb.fmt(dr)))
        idx2 = [t for t, (a, c) in enumerate(pairs) if not (a >= nK0 and a == c)]
        QO = list(QD)
        _, oa, orr = rkb.pivoted_gs(QO, [Qp[t] for t in idx2], mp.mpf(10) ** -40 * big)
        print("  all other pairs add %d to that span (largest residual %s)" % (len(QO) - len(QD), rkb.fmt(orr if oa is None else oa)))
    print("total time %.0f s" % (time.time() - t0))


if __name__ == "__main__":
    main()
