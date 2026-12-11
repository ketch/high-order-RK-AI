"""Second-order test of smoothness at a stored method [N]: is the tangent dimension of tangent.py the local dimension?

With J the Jacobian of the caterpillar conditions (random-product rows as in tangent.py), take random v in ker J and the
second-order terms q(v) = (1/2) d^2/de^2 g(x + e v) at e = 0 of every row g. If the solution set is smooth of dimension
dim ker J at x, then for every v in ker J there is a curve x + e v + e^2 u + ... in it, so q(v) + J u = 0 is solvable:
q(v) lies in the column space of J. If rank [J | q(v1) q(v2) q(v3)] > rank J, the point is singular or the solution
set is not reduced there, and the local dimension is smaller than the tangent dimension (or the point is singular).
Passing the test is evidence (not proof) that the tangent dimension is the local dimension.

Usage (repository root): python3 realization/erk_dirk_map/second.py NAME [keepO]
"""
import random
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import tangent as T  # noqa: E402

R = T.R


NV = 3


def main():
    global NV
    for a in sys.argv[2:]:
        if a.startswith("nv="):
            NV = int(a[3:])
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
    extra = None
    if keepO:
        g = R.zeros(n)
        for t, (i, j) in enumerate(idx):
            if i == s - 1:
                g[t] = R.ONE
        extra = g
    allrows = rows + ([extra] if keepO else [])
    V = R.zeros(n, len(allrows))
    for k, g in enumerate(allrows):
        V[:, k] = g
    tol = R.ONE // 10 ** 30
    piv, B, small, large = R.echelon(V, tol)
    r = len(piv)
    print(f"{name} keepO={keepO}: unknowns {n}, rank {r}, tangent dimension {n - r}; "
          f"pivots {R.flt(small):.1e} / rejected {R.flt(large):.1e}", flush=True)
    free = [i for i in range(n) if i not in set(piv)]
    order = sorted(range(r), key=lambda k: -piv[k])
    vs = []
    names = [f"a{i + 1},{j + 1}" for (i, j) in idx] + [f"b{i + 1}" for i in range(s)]
    single = "single" in sys.argv[2:]
    if single:
        print("   free unknowns:", [names[fi] for fi in free], flush=True)
    for trial in range(len(free) if single else NV):
        v = R.zeros(n)
        for fi in free:
            v[fi] = (R.ONE if fi == free[trial] else 0) if single else rng.randint(-5, 5) * R.ONE
        for k in order:
            i0 = piv[k]
            acc = sum((B[i, k] * v[i]) >> R.BITS for i in range(i0 + 1, n))
            v[i0] = -((acc << R.BITS) // B[i0, k])
        vm = max(abs(x) for x in v)
        v = (v << R.BITS) // vm
        Jv = max(abs(sum((g[i] * v[i]) >> R.BITS for i in range(n))) for g in allrows)
        print(f"   v{trial}: max |J v| (rows of norm 1, |v| = 1) = {R.flt(Jv):.1e}", flush=True)
        vs.append(v)
    # second-order coefficients
    Q = []
    for v in vs:
        Av = R.zeros(s, s)
        for t, (i, j) in enumerate(idx):
            Av[i, j] = v[t]
        cv = Av.sum(axis=1)
        bv = v[nA:]
        q = []
        for co, m in zip(coefs, scales):
            v0, v1, v2 = one.copy(), R.zeros(s), R.zeros(s)
            for k in range(L - 1, -1, -1):
                al, be, ga = co[k]
                Mx = lambda x: al * R.matmul(A, x) + be * R.mul(c, x) + ga * x
                Md = lambda x: al * R.matmul(Av, x) + be * R.mul(cv, x)
                v0, v1, v2 = Mx(v0), Mx(v1) + Md(v0), Mx(v2) + Md(v1)
            val = sum((b[i] * v2[i] + bv[i] * v1[i]) >> R.BITS for i in range(s))
            q.append((val << R.BITS) // m)
        if keepO:
            q.append(0)  # c_n - 1 is linear
        Q.append(q)
    if "check" in sys.argv[2:]:  # finite-difference check of q(v0) on the first rows, in mpmath (100 digits)
        import mpmath as mp
        mp.mp.dps = 120
        tom = lambda z: mp.mpf(int(z)) / mp.mpf(2) ** R.BITS
        v = vs[0]

        def gval(co, e):
            Ae = [[tom(A[i, j]) for j in range(s)] for i in range(s)]
            be_ = [tom(b[i]) for i in range(s)]
            for t, (i, j) in enumerate(idx):
                Ae[i][j] += e * tom(v[t])
            for i in range(s):
                be_[i] += e * tom(v[nA + i])
            ce = [mp.fsum(Ae[i]) for i in range(s)]
            r = [mp.mpf(1)] * s
            for k in range(L - 1, -1, -1):
                al, be, ga = co[k]
                r = [al * mp.fsum(Ae[i][j] * r[j] for j in range(s)) + be * ce[i] * r[i] + ga * r[i] for i in range(s)]
            return mp.fsum(be_[i] * r[i] for i in range(s))
        h = mp.mpf(10) ** -30
        for k in range(3):
            fd = (gval(coefs[k], h) + gval(coefs[k], -h) - 2 * gval(coefs[k], 0)) / (2 * h * h)
            print(f"   check row {k}: q from the recursion {mp.nstr(tom(Q[0][k]) * tom(scales[k]), 12)}, finite difference {mp.nstr(fd, 12)}", flush=True)
    # column space of J (N' x n) and of [J | Q]
    Np = len(allrows)
    W = R.zeros(Np, n)
    for k, g in enumerate(allrows):
        W[k, :] = g
    W2 = R.zeros(Np, n + len(Q))
    W2[:, :n] = W
    for a, q in enumerate(Q):
        W2[:, n + a] = q
    if single:
        p1, _, s1, l1 = R.echelon(W, R.ONE // 10 ** 30)
        for a, q in enumerate(Q):
            W1 = R.zeros(Np, n + 1)
            W1[:, :n] = W
            W1[:, n] = q
            p2, _, s2, l2 = R.echelon(W1, R.ONE // 10 ** 30)
            print(f"   direction {names[free[a]]} (+ pivot unknowns): rank J = {len(p1)}, with q: {len(p2)}", flush=True)
        return
    for d in (20, 30, 40):
        p1, _, s1, l1 = R.echelon(W, R.ONE // 10 ** d)
        p2, _, s2, l2 = R.echelon(W2, R.ONE // 10 ** d)
        print(f"   tol 1e-{d}: rank J = {len(p1)} (pivots {R.flt(s1):.1e} / rejected {R.flt(l1):.1e}); "
              f"rank [J | q(v1..v3)] = {len(p2)} (pivots {R.flt(s2):.1e} / rejected {R.flt(l2):.1e})", flush=True)


if __name__ == "__main__":
    main()
