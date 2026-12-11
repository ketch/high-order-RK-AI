"""Second-order tangent cone at a stored method [N]: an upper bound for the local dimension at a singular point.

With J, K = ker J (dimension d) and the second-order terms q as in second.py, write v = sum x_f K_f (K_f a basis of K)
and Phi(x) = P q(v), where P maps onto the cokernel of J (left null vectors of J). A curve in the solution set with
tangent v exists only if Phi(x) = 0. The common zeros of the m independent quadratic forms Phi form the second-order
tangent cone; its dimension bounds the local dimension from above (and equals it in the usual cases).
The dimension of {Phi = 0} in C^d is found by random affine slices and Newton's method (as vardim2.py).

Usage (repository root): python3 realization/erk_dirk_map/cone.py NAME [keepO]
"""
import random
import sys
from pathlib import Path

import mpmath as mp
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import tangent as T  # noqa: E402

R = T.R
mp.mp.dps = 50


def main():
    name = sys.argv[1]
    keepO = "keepO" in sys.argv[2:]
    nm, f, s, p, kind, digits = T.FILES[name]
    if name == "rk4":
        nm = "erk4"
    else:
        R.METHODS[nm] = (f, s, p, kind, digits, "")
    M = R.Method(nm)
    A, b, c = M.A, M.b, M.c
    idx = T.unknowns(M, kind, keepO)
    nA = len(idx)
    n = nA + s
    rng = random.Random(7)
    L = p - 1
    N = n + 30
    one = R.zeros(s)
    one.fill(R.ONE)
    rows, coefs, scales = [], [], []
    for _ in range(N):
        co = [(rng.randint(-3, 3), rng.randint(-3, 3), rng.randint(1, 4) * rng.choice((-1, 1))) for _ in range(L)]
        right = [None] * (L + 1)
        right[L] = one.copy()
        for k in range(L - 1, -1, -1):
            al, be, ga = co[k]
            right[k] = al * R.matmul(A, right[k + 1]) + be * R.mul(c, right[k + 1]) + ga * right[k + 1]
        left = [None] * (L + 1)
        left[0] = b.copy()
        for k in range(L):
            al, be, ga = co[k]
            left[k + 1] = al * R.matmul(A.T, left[k]) + be * R.mul(c, left[k]) + ga * left[k]
        g = R.zeros(n)
        for k in range(L):
            al, be, ga = co[k]
            lk, rk = left[k], right[k + 1]
            for t, (i, j) in enumerate(idx):
                g[t] += (al * lk[i] * rk[j] + be * lk[i] * rk[i]) >> R.BITS
        for i in range(s):
            g[nA + i] = right[0][i]
        m = max(abs(x) for x in g)
        if m == 0:
            continue
        rows.append((g << R.BITS) // m)
        coefs.append(co)
        scales.append(m)
    if keepO:
        g = R.zeros(n)
        for t, (i, j) in enumerate(idx):
            if i == s - 1:
                g[t] = R.ONE
        rows.append(g)
    V = R.zeros(n, len(rows))
    for k, g in enumerate(rows):
        V[:, k] = g
    piv, B, small, large = R.echelon(V, R.ONE // 10 ** 30)
    r = len(piv)
    free = [i for i in range(n) if i not in set(piv)]
    d = len(free)
    print(f"{name} keepO={keepO}: unknowns {n}, rank {r}, kernel dimension {d}", flush=True)
    order = sorted(range(r), key=lambda k: -piv[k])
    Kb = []
    for fi in free:
        v = R.zeros(n)
        v[fi] = R.ONE
        for k in order:
            i0 = piv[k]
            acc = sum((B[i, k] * v[i]) >> R.BITS for i in range(i0 + 1, n))
            v[i0] = -((acc << R.BITS) // B[i0, k])
        Kb.append(v)

    def q_of(v):
        Av = R.zeros(s, s)
        for t, (i, j) in enumerate(idx):
            Av[i, j] = v[t]
        cv = Av.sum(axis=1)
        bv = v[nA:]
        out = []
        for co, m in zip(coefs, scales):
            v0, v1, v2 = one.copy(), R.zeros(s), R.zeros(s)
            for k in range(L - 1, -1, -1):
                al, be, ga = co[k]
                Mx = lambda x: al * R.matmul(A, x) + be * R.mul(c, x) + ga * x
                Md = lambda x: al * R.matmul(Av, x) + be * R.mul(cv, x)
                v0, v1, v2 = Mx(v0), Mx(v1) + Md(v0), Mx(v2) + Md(v1)
            val = sum((b[i] * v2[i] + bv[i] * v1[i]) >> R.BITS for i in range(s))
            out.append((val << R.BITS) // m)
        if keepO:
            out.append(0)
        return out
    tom = lambda z: mp.mpf(int(z)) / mp.mpf(2) ** R.BITS
    Qd = [q_of(v) for v in Kb]
    Bf = {}
    for a in range(d):
        Bf[(a, a)] = [tom(x) for x in Qd[a]]
        for e in range(a + 1, d):
            qq = q_of(Kb[a] + Kb[e])
            Bf[(a, e)] = [(tom(x) - tom(y) - tom(z)) / 2 for x, y, z in zip(qq, Qd[a], Qd[e])]
    Np = len(rows)
    Jm = mp.matrix(Np, n)
    for k, g in enumerate(rows):
        for i in range(n):
            Jm[k, i] = tom(g[i])
    U, S, Vt = mp.svd_r(Jm, full_matrices=True)
    top = max(abs(S[i]) for i in range(len(S)))
    keep = [i for i in range(len(S)) if abs(S[i]) > mp.mpf(10) ** -30 * top]
    rk = len(keep)
    drop = [abs(S[i]) for i in range(len(S)) if i not in keep]
    print(f"   rank of J by SVD: {rk} (smallest kept {mp.nstr(min(abs(S[i]) for i in keep), 3)}, "
          f"largest dropped {mp.nstr(max(drop) if drop else 0, 3)})", flush=True)
    Y = [U.column(i) for i in range(Np) if i not in keep]
    # check: Y is orthogonal to the columns of J
    print(f"   max |Y^T J| = {mp.nstr(max(abs(mp.fsum(y[k] * Jm[k, i] for k in range(Np))) for y in Y for i in range(n)), 3)}", flush=True)
    keys = sorted(Bf)
    Pm = mp.matrix(len(Y), len(keys))
    for a, y in enumerate(Y):
        for e, key in enumerate(keys):
            Pm[a, e] = mp.fsum(y[i] * Bf[key][i] for i in range(Np))
    U2, S2, V2 = mp.svd_r(Pm)
    bmax = max(abs(x) for key in Bf for x in Bf[key])  # size of the second-order terms (Y is orthonormal)
    top2 = bmax
    sv2 = sorted([abs(S2[i]) / bmax for i in range(len(S2))], reverse=True)
    m = sum(1 for x in sv2 if x > mp.mpf(10) ** -25)
    if m == 0:
        print(f"   second-order terms lie in the column space of J (largest projection {mp.nstr(sv2[0], 3)} relative): "
              f"cone = kernel, dimension {d}", flush=True)
        return
    print(f"   image of the second-order map in the cokernel: dimension {m}; relative singular values "
          f"{[mp.nstr(x, 3) for x in sv2[:m + 2]]}", flush=True)
    # quadratic forms Phi_k(x) = sum_{a<=e} coef x_a x_e, k = 1..m (rows of U2^T Pm)
    Cq = np.zeros((m, d, d))
    for k in range(m):
        for e, (a1, a2) in enumerate(keys):
            val = float(mp.fsum(U2[i, k] * Pm[i, e] for i in range(len(Y))) / top2)
            if a1 == a2:
                Cq[k, a1, a1] += val
            else:
                Cq[k, a1, a2] += val
                Cq[k, a2, a1] += val
    for k in range(m):  # each form scaled to largest coefficient 1
        Cq[k] /= np.max(np.abs(Cq[k]))
    nrng = np.random.default_rng(3)
    found = {}
    for ksl in range(d + 1):
        Ls = nrng.standard_normal((ksl, d)) + 1j * nrng.standard_normal((ksl, d))
        l0 = nrng.standard_normal(ksl) + 1j * nrng.standard_normal(ksl)
        G = lambda x: np.concatenate([np.einsum("kij,i,j->k", Cq, x, x), Ls @ x - l0])
        DG = lambda x: np.concatenate([2 * np.einsum("kij,j->ki", Cq, x), Ls], axis=0)
        ok = 0
        for _ in range(30):
            x = nrng.standard_normal(d) + 1j * nrng.standard_normal(d)
            for _ in range(100):
                gx = G(x)
                if np.linalg.norm(gx) < 1e-12:
                    break
                x = x + np.linalg.lstsq(DG(x), -gx, rcond=None)[0]
            if np.linalg.norm(G(x)) > 1e-9 or np.linalg.norm(x) < 1e-6:
                continue
            ok += 1
            sv = np.linalg.svd(2 * np.einsum("kij,j->ki", Cq, x), compute_uv=False)
            dim = d - int(np.sum(sv > 1e-8 * max(sv[0], 1e-300)))
            found.setdefault(dim, set()).add(ksl)
        if ok == 0 and ksl > 0:
            break
    print(f"   cone {{Phi = 0}} in C^{d}: local dimensions found (with the slice counts) "
          f"{ {k: sorted(v) for k, v in found.items()} }", flush=True)


if __name__ == "__main__":
    main()
