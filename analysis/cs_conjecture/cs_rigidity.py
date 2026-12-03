"""First-order (local) rigidity test of c_s on the solution set of the order conditions.

Usage: python cs_rigidity.py <kind> <path> <s> <p> [--dps D] [--refine K] [--emb i] [--move]

kind: ab    lines 'a i j value' / 'b i value' (other lines and '#' ignored)
      flat  one number per line: strict lower A row by row, then b ('#' headers)
      step  Stepanov's encoded file (decoded by verify_stepanov15.load)
      moen  Moenius JSON with embeddings (--emb selects one)

Unknowns x = (strict lower A row by row, b), as in search/rkfast.py; residuals
r_t = gamma(t) b.Phi(t) - 1 for all trees t with |t| <= p; J = dr/dx in mpmath (dps D).
Singular values of J are the square roots of the eigenvalues of G = J^T J (mpmath eigsy);
the numerical rank is set at the largest gap in log10(sigma). N = orthonormal null-space basis.
For a function f(x) (c_s, b_2, the D(1) defects d_j = sum_i b_i a_ij - b_j (1 - c_j))
we report |N^T grad f| / |grad f|: about 0 means f is constant to first order on the
solution set (if the point is a smooth point of it); O(1) means it can vary to first order.
--move: step eps along the tangent direction N N^T grad(c_s), project back with min-norm
Newton steps, and report the change of c_s (a check that does not rely on smoothness).
--refine K: K min-norm Newton steps before the test (for float64 inputs).
"""
import argparse
from fractions import Fraction
import json
import os
import sys
import time

import mpmath as mp
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "search"))
sys.path.insert(0, ROOT)


def num(v):
    return mp.mpf(Fraction(v).numerator) / Fraction(v).denominator if "/" in v else mp.mpf(v)


def load(kind, path, s, emb):
    A = [[mp.mpf(0)] * s for _ in range(s)]
    b = [mp.mpf(0)] * s
    if kind == "ab":
        for line in open(path):
            w = line.split()
            if not w or w[0].startswith("#"):
                continue
            if w[0] == "a":
                A[int(w[1]) - 1][int(w[2]) - 1] = num(w[3])
            elif w[0] == "b":
                b[int(w[1]) - 1] = num(w[2])
    elif kind == "flat":
        v = [mp.mpf(l.split()[0]) for l in open(path) if l.strip() and not l.startswith("#")]
        m = s * (s - 1) // 2
        assert len(v) == m + s, (len(v), m + s)
        k = 0
        for i in range(1, s):
            for j in range(i):
                A[i][j] = v[k]
                k += 1
        b = v[m:]
    elif kind == "step":
        dps = mp.mp.dps
        import verify_stepanov15 as vs      # sets mp.dps = 60 on import
        mp.mp.dps = dps
        vs.NUM.update(sqrt3=mp.sqrt(3), sqrt7=mp.sqrt(7), sqrt21=mp.sqrt(21),
                      alpha=mp.sqrt((7 + 2 * mp.sqrt(7)) / 21),
                      beta=mp.sqrt((7 - 2 * mp.sqrt(7)) / 21))
        _, bk, Ak, _, _, _ = vs.load(path, s)   # exact elements of Q(sqrt3, alpha)
        A = [[vs.k_to_mp(a) for a in row] for row in Ak]
        b = [vs.k_to_mp(v) for v in bk]
    elif kind == "moen":
        d = json.load(open(path))
        co = d["embeddings"][emb]["coefficients"]
        for k, v in co.items():
            if k[0] == "a":
                i, j = map(int, k[1:].split(","))
                A[i - 1][j - 1] = mp.mpf(v)
            else:
                b[int(k[1:]) - 1] = mp.mpf(v)
    for i in range(s):
        for j in range(i, s):
            assert A[i][j] == 0, "not explicit"
    x = [A[i][j] for i in range(1, s) for j in range(i)] + list(b)
    return np.array(x, dtype=object)


def eig_gram(J):
    G = J.T @ J
    n = G.shape[0]
    E, Q = mp.eigsy(mp.matrix(G.tolist()))
    E = [E[i] for i in range(n)]
    order = sorted(range(n), key=lambda i: E[i])
    E = [E[i] for i in order]
    Qn = np.array([[Q[r, i] for i in order] for r in range(n)], dtype=object)
    return E, Qn


def null_split(E):
    sv = [mp.sqrt(abs(e)) for e in E]   # |E|: eigenvalues below the rounding floor can be < 0
    lg = [float(mp.log10(v)) if v > 0 else -1e6 for v in sv]
    gaps = [lg[i + 1] - lg[i] for i in range(len(lg) - 1)]
    k = int(np.argmax(gaps)) + 1          # null dim = k
    return sv, k, gaps[k - 1]


RTOL = 0


def newton_minnorm(ev, x, steps, tol):
    for it in range(steps):
        r, J = ev.residual_jacobian(x)
        rn = max(abs(v) for v in r)
        if rn < tol:
            return x, rn
        E, Q = eig_gram(J)
        sv, k, _ = null_split(E)
        if RTOL:   # rank by relative threshold instead of the largest gap
            k = sum(1 for v in sv if v <= mp.mpf(RTOL) * sv[-1])
        g = J.T @ r
        y = Q[:, k:].T @ g
        y = np.array([y[i] / E[k + i] for i in range(len(y))], dtype=object)
        x = x - Q[:, k:] @ y
    r = ev.residual(x)
    return x, max(abs(v) for v in r)


def grads(s, x, m):
    """Gradients of c_s, b_2, and D(1) defects d_j (j = 1..s) w.r.t. x; also values of d_j."""
    idx = {}
    k = 0
    for i in range(1, s):
        for j in range(i):
            idx[(i, j)] = k
            k += 1
    A = [[mp.mpf(0)] * s for _ in range(s)]
    for (i, j), kk in idx.items():
        A[i][j] = x[kk]
    b = list(x[m:])
    c = [sum(A[i]) for i in range(s)]
    n = m + s
    z = lambda: np.array([mp.mpf(0)] * n, dtype=object)
    gcs = z()
    for j in range(s - 1):
        gcs[idx[(s - 1, j)]] = mp.mpf(1)
    gb2 = z()
    gb2[m + 1] = mp.mpf(1)
    dvals, dgr = [], []
    for j in range(s):
        dvals.append(sum(b[i] * A[i][j] for i in range(s)) - b[j] * (1 - c[j]))
        g = z()
        for i in range(j + 1, s):          # d/d a_ij of b_i a_ij
            g[idx[(i, j)]] += b[i]
        for kk in range(j):                # d/d a_jk of b_j c_j
            g[idx[(j, kk)]] += b[j]
        for i in range(s):                 # d/d b_i
            g[m + i] += A[i][j] - (1 - c[j] if i == j else 0)
        dgr.append(g)
    return c, b, gcs, gb2, dvals, dgr


def proj(N, g):
    gn = mp.sqrt(sum(v * v for v in g))
    if gn == 0:
        return mp.mpf(0)
    y = N.T @ g
    return mp.sqrt(sum(v * v for v in y)) / gn


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("kind")
    ap.add_argument("path")
    ap.add_argument("s", type=int)
    ap.add_argument("p", type=int)
    ap.add_argument("--dps", type=int, default=100)
    ap.add_argument("--refine", type=int, default=0)
    ap.add_argument("--emb", type=int, default=0)
    ap.add_argument("--move", action="store_true")
    ap.add_argument("--eps", type=float, default=1e-8)
    ap.add_argument("--rtol", type=float, default=0, help="refinement: rank threshold sigma/sigma_max")
    ap.add_argument("--walk", type=int, default=0, help="number of random null-space walks")
    ap.add_argument("--weps", type=float, default=1e-3)
    a = ap.parse_args()
    mp.mp.dps = a.dps
    global RTOL
    RTOL = a.rtol
    from rkfast import Evaluator
    t0 = time.time()
    s, p = a.s, a.p
    x = load(a.kind, a.path, s, a.emb)
    ev = Evaluator(s, p, dtype=object, one=mp.mpf(1))
    m = ev.m
    tol = mp.mpf(10) ** (-(a.dps * 2 // 3))
    if a.refine:
        x, rn = newton_minnorm(ev, x, a.refine, tol)
        print(f"refined: max|r| = {mp.nstr(rn, 3)}")
    r, J = ev.residual_jacobian(x)
    print(f"{a.path} emb={a.emb} s={s} p={p} conditions={len(r)} unknowns={ev.nvar} dps={a.dps}")
    print(f"max|r| = {mp.nstr(max(abs(v) for v in r), 3)}   ({time.time()-t0:.0f} s)")
    E, Q = eig_gram(J)
    sv, k, gap = null_split(E)
    print(f"null dim = {k}; rank = {ev.nvar - k}; gap: sigma_{k} = {mp.nstr(sv[k-1], 3)} "
          f"-> sigma_{k+1} = {mp.nstr(sv[k], 3)} (factor 10^{gap:.1f}); sigma_max = {mp.nstr(sv[-1], 3)}")
    print("smallest nonzero sigmas:", " ".join(mp.nstr(v, 3) for v in sv[k:k + 4]))
    N = Q[:, :k]
    c, b, gcs, gb2, dvals, dgr = grads(s, x, m)
    jl = max(j for j in range(s) if abs(b[j]) > mp.mpf(10) ** -20)
    print(f"c_s = {mp.nstr(c[-1], 20)}   b_s = {mp.nstr(b[-1], 6)}   last stage with b != 0: {jl+1}, "
          f"c = {mp.nstr(c[jl], 12)}")
    print(f"max|D(1) defect| = {mp.nstr(max(abs(d) for d in dvals), 3)}")
    pcs = proj(N, gcs)
    print(f"RESULT |N^T grad c_s|/|grad c_s| = {mp.nstr(pcs, 3)}")
    print(f"       |N^T grad b_2|/|grad b_2| = {mp.nstr(proj(N, gb2), 3)}")
    pd = [proj(N, g) for g in dgr]
    print("       D(1) defects d_j, |N^T grad d_j|/|grad d_j|: "
          + " ".join(f"{j+1}:{mp.nstr(v, 2)}" for j, v in enumerate(pd)))
    if a.move and pcs > mp.mpf(10) ** -10:
        t = N @ (N.T @ gcs)
        t = t / mp.sqrt(sum(v * v for v in t))
        eps = mp.mpf(a.eps)
        x2, rn = newton_minnorm(ev, x + eps * t, 30, tol)
        c2 = sum(x2[ev.m - (s - 1) + j] for j in range(s - 1))
        dx = mp.sqrt(sum(v * v for v in (x2 - x)))
        print(f"MOVE eps={a.eps}: back on solution set with max|r| = {mp.nstr(rn, 3)}, |dx| = "
              f"{mp.nstr(dx, 3)}, delta c_s = {mp.nstr(c2 - c[-1], 6)} "
              f"(first-order prediction {mp.nstr(eps * mp.sqrt(sum(v*v for v in N.T @ gcs)), 6)})")
    rng = np.random.default_rng(12345)
    for w in range(a.walk):
        t = N @ np.array([mp.mpf(float(v)) for v in rng.normal(size=k)], dtype=object)
        t = t / mp.sqrt(sum(v * v for v in t))
        x2, rn = newton_minnorm(ev, x + mp.mpf(a.weps) * t, 30, tol)
        c2, b2v, _, _, d2, _ = grads(s, x2, m)
        dx = mp.sqrt(sum(v * v for v in (x2 - x)))
        print(f"WALK {w} eps={a.weps}: max|r| = {mp.nstr(rn, 3)}, |dx| = {mp.nstr(dx, 3)}, "
              f"delta c_s = {mp.nstr(c2[-1] - c[-1], 3)}, delta b_2 = {mp.nstr(b2v[1] - b[1], 3)}, "
              f"max|D(1)| = {mp.nstr(max(abs(d) for d in d2), 3)}")
    print(f"time {time.time()-t0:.0f} s")


if __name__ == "__main__":
    main()
