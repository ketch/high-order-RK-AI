"""Check A: second-order structure at Zhang's DIRK (10, 11), own code [N].

Unknowns: the entries a_ij (i >= j) of A except a_11 (stage 1 stays explicit: row 1 of A is zero), and b.
Equations: the caterpillar conditions b w(A, C) 1 = int_0^1 w(J, t) 1 for all words of length <= 9 (C = diag(A 1)).
Option keepO: a_nn = 0 is fixed and c_n - 1 = 0 is added. Option fixzeros: every a_ii that is 0 in the method stays 0.

Computes J (first-order jets), K = ker J, and the second-order terms q(v) = (1/2) D^2 F[v, v] for v in K (second-order
jets, by polarization). Phi(x) = (q(Kx) projected on the orthogonal complement of the column space of J) are the
quadratic conditions a tangent vector must satisfy to be the tangent of a curve of solutions. We then test whether
each quadratic form lies in the span of products delta_i delta_j, where delta_i(x) = change of a_ii for the explicit
stages i (a_ii = 0 in the method), i.e. whether the obstructions involve only the diagonal entries of explicit stages,
and whether the forms restricted to delta = 0 vanish. If Phi depends only on delta and its only common zero in delta
is 0, the second-order cone is exactly {delta = 0}: explicit stages cannot be made implicit to second order.

Usage: python3 cone_check.py [keepO] [fixzeros]
"""
import sys
import time
from fractions import Fraction
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import zhang10_check as Z  # noqa: E402

mp.mp.dps = 110
import os
P = int(os.environ.get("CONE_P", "10"))


class J2:
    __slots__ = ("a", "b", "c")

    def __init__(self, a, b=0, c=0):
        self.a, self.b, self.c = a, b, c

    def __add__(self, o):
        return J2(self.a + o.a, self.b + o.b, self.c + o.c)

    def __sub__(self, o):
        return J2(self.a - o.a, self.b - o.b, self.c - o.c)

    def __mul__(self, o):
        return J2(self.a * o.a, self.a * o.b + self.b * o.a, self.a * o.c + self.b * o.b + self.c * o.a)


def words_exact(L):
    out = []
    fr = [("", {0: Fraction(1)})]
    allw = list(fr)
    for _ in range(L):
        nf = []
        for w, f in fr:
            nf.append(("A" + w, {k + 1: x / (k + 1) for k, x in f.items()}))
            nf.append(("C" + w, {k + 1: x for k, x in f.items()}))
        allw += nf
        fr = nf
    for w, f in allw:
        e = sum(x / (k + 1) for k, x in f.items())
        out.append((w, mp.mpf(e.numerator) / e.denominator))
    return out


def main():
    keepO = "keepO" in sys.argv
    fixz = "fixzeros" in sys.argv
    t0 = time.time()
    A0, b0, _ = Z.load()
    s = A0.rows
    explicit = [i for i in range(s) if A0[i, i] == 0]
    unk = []
    for i in range(s):
        for j in range(i + 1):
            if i == 0:
                continue  # row 1 zero
            if i == j and keepO and i == s - 1:
                continue
            if i == j and fixz and i in explicit:
                continue
            unk.append(("a", i, j))
    unk += [("b", i, None) for i in range(s)]
    n = len(unk)
    W = words_exact(P - 1)
    print("unknowns %d, equations %d (+1 if keepO); explicit stages (1-based) %s; keepO=%s fixzeros=%s"
          % (n, len(W), [i + 1 for i in explicit], keepO, fixz))

    def F(v1, v2=None):
        """Jets of all equations at x0 + e v1 (+ e^2 v2 for nothing; v2 unused): returns list of J2."""
        Aj = [[J2(A0[i, j]) for j in range(s)] for i in range(s)]
        bj = [J2(b0[i]) for i in range(s)]
        for (kind, i, j), d in zip(unk, v1):
            if d == 0:
                continue
            if kind == "a":
                Aj[i][j] = J2(Aj[i][j].a, d)
            else:
                bj[i] = J2(bj[i].a, d)
        c = []
        for i in range(s):
            acc = J2(mp.mpf(0))
            for j in range(i + 1):
                acc = acc + Aj[i][j]
            c.append(acc)
        cols = {"": [J2(mp.mpf(1)) for _ in range(s)]}
        for w, _ in W[1:]:
            v = cols[w[1:]]
            if w[0] == "A":
                col = []
                for i in range(s):
                    acc = J2(mp.mpf(0))
                    for j in range(i + 1):
                        acc = acc + Aj[i][j] * v[j]
                    col.append(acc)
            else:
                col = [c[i] * v[i] for i in range(s)]
            cols[w] = col
        out = []
        for w, e in W:
            acc = J2(-e)
            for i in range(s):
                acc = acc + bj[i] * cols[w][i]
            out.append(acc)
        if keepO:
            out.append(c[s - 1] - J2(mp.mpf(1)))
        return out

    base = F([0] * n)
    print("max |F(x0)| = %s (%.0f s)" % (mp.nstr(max(abs(x.a) for x in base), 3), time.time() - t0))
    m = len(base)
    Jm = mp.matrix(m, n)
    for a in range(n):
        e = [0] * n
        e[a] = mp.mpf(1)
        col = F(e)
        for r in range(m):
            Jm[r, a] = col[r].b
    print("J built (%.0f s)" % (time.time() - t0)); sys.stdout.flush()
    G = Jm.T * Jm
    ev, V = mp.eigsy(G)
    order = sorted(range(n), key=lambda i: abs(ev[i]))
    evs = [abs(ev[i]) for i in order]
    # gap
    kdim = None
    for t in range(n - 1):
        if evs[t] < mp.mpf(10) ** -70 and evs[t + 1] > mp.mpf(10) ** -50:
            kdim = t + 1
    print("eigenvalues of J^T J near the gap:", [mp.nstr(x, 3) for x in evs[:12]])
    print("kernel dimension", kdim, "rank", n - kdim)
    K = [[V[r, order[t]] for r in range(n)] for t in range(kdim)]
    # orthonormal basis of col(J): U = J V_r / sigma
    Ucols = []
    for t in range(kdim, n):
        vv = [V[r, order[t]] for r in range(n)]
        u = [sum(Jm[i, r] * vv[r] for r in range(n)) for i in range(m)]
        nr = mp.sqrt(sum(x * x for x in u))
        Ucols.append([x / nr for x in u])

    def proj_out(q):
        q = list(q)
        for _ in range(2):  # twice for stability
            for u in Ucols:
                d = sum(u[i] * q[i] for i in range(m))
                q = [q[i] - d * u[i] for i in range(m)]
        return q

    def qvec(v):
        out = F(v)
        return [x.c for x in out]

    # bilinear form B(a, b) = (q(Ka + Kb) - q(Ka) - q(Kb)) / 2; diagonal B(a, a) = q(Ka)
    Kv = [[K[t][r] for r in range(n)] for t in range(kdim)]
    qd = [proj_out(qvec(Kv[a])) for a in range(kdim)]
    B = {}
    for a in range(kdim):
        B[(a, a)] = qd[a]
        for bb in range(a + 1, kdim):
            qs = proj_out(qvec([Kv[a][r] + Kv[bb][r] for r in range(n)]))
            B[(a, bb)] = [(qs[i] - qd[a][i] - qd[bb][i]) / 2 for i in range(m)]
    print("second-order terms done (%.0f s)" % (time.time() - t0)); sys.stdout.flush()
    # span of the image: Gram of the B vectors
    keys = sorted(B)
    nb = len(keys)
    Gb = mp.matrix(nb, nb)
    for x in range(nb):
        for y in range(x, nb):
            Gb[x, y] = Gb[y, x] = sum(B[keys[x]][i] * B[keys[y]][i] for i in range(m))
    evb, Vb = mp.eigsy(Gb)
    ob = sorted(range(nb), key=lambda i: -abs(evb[i]))
    print("eigenvalues of the Gram matrix of the second-order terms (largest first):",
          [mp.nstr(abs(evb[i]), 3) for i in ob[:8]])
    mimg = sum(1 for i in ob if abs(evb[i]) > mp.mpf(10) ** -70)
    print("dimension of the image of the second-order map in the cokernel:", mimg)
    # orthonormal basis of the image
    basis = []
    for i in ob[:mimg]:
        vec = [sum(Vb[x, i] * B[keys[x]][r] for x in range(nb)) for r in range(m)]
        nr = mp.sqrt(sum(z * z for z in vec))
        basis.append([z / nr for z in vec])
    # quadratic forms Q_l[a][b] = <basis_l, B(a,b)>
    Q = []
    for l in range(mimg):
        Ml = mp.matrix(kdim, kdim)
        for (a, bb), vec in B.items():
            val = sum(basis[l][i] * vec[i] for i in range(m))
            Ml[a, bb] = Ml[bb, a] = val
        Q.append(Ml)
    # delta forms: delta_i(x) = sum_a x_a K_a[idx of a_ii], for explicit stages i that are unknowns
    dl = []
    for i in explicit:
        if ("a", i, i) in unk:
            r = unk.index(("a", i, i))
            dl.append((i + 1, [Kv[a][r] for a in range(kdim)]))
    print("explicit stages whose a_ii is free:", [x[0] for x in dl])
    # Test: Q_l in span{ sym(delta_i delta_j) } ?  Solve least squares on the d x d entries.
    gens = []
    for x in range(len(dl)):
        for y in range(x, len(dl)):
            u, v = dl[x][1], dl[y][1]
            M = mp.matrix(kdim, kdim)
            for a in range(kdim):
                for bb in range(kdim):
                    M[a, bb] = (u[a] * v[bb] + u[bb] * v[a]) / 2
            gens.append(((dl[x][0], dl[y][0]), M))
    flat = lambda M: [M[a, bb] for a in range(kdim) for bb in range(a, kdim)]
    if gens:
        Gm = mp.matrix(len(flat(gens[0][1])), len(gens))
        for t, (_, M) in enumerate(gens):
            for r, z in enumerate(flat(M)):
                Gm[r, t] = z
        for l, Ml in enumerate(Q):
            y = mp.matrix(flat(Ml))
            coef = mp.qr_solve(Gm, y)[0]
            resid = y - Gm * coef
            nrm = mp.sqrt(sum(z * z for z in y))
            print("form %d: norm %s; relative residual after fitting by products delta_i delta_j: %s; coefficients %s"
                  % (l, mp.nstr(nrm, 3), mp.nstr(mp.sqrt(sum(z * z for z in resid)) / nrm, 3),
                     [(g[0], mp.nstr(cf / nrm, 4)) for g, cf in zip(gens, coef)]))
    # forms restricted to the subspace delta = 0
    if dl:
        Dm = mp.matrix(len(dl), kdim)
        for x, (_, u) in enumerate(dl):
            for a in range(kdim):
                Dm[x, a] = u[a]
        # null space of Dm
        U2, S2, V2 = mp.svd_r(Dm, full_matrices=True)
        rk = sum(1 for i in range(min(Dm.rows, Dm.cols)) if S2[i] > mp.mpf(10) ** -50)
        Nb = [[V2[t, a] for a in range(kdim)] for t in range(rk, kdim)]
        print("delta forms: rank %d; subspace delta = 0 has dimension %d" % (rk, len(Nb)))
        for l, Ml in enumerate(Q):
            mx = 0
            for x in Nb:
                for y in Nb:
                    val = sum(x[a] * Ml[a, bb] * y[bb] for a in range(kdim) for bb in range(kdim))
                    mx = max(mx, abs(val))
            print("  form %d on delta = 0: largest entry %s" % (l, mp.nstr(mx, 3)))
    print("done (%.0f s)" % (time.time() - t0))


if __name__ == "__main__":
    main()
