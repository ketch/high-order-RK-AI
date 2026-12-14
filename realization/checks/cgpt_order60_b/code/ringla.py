"""Ring-generic pieces for the preparations (check B, order 60).

A preparation (README, "Rational certificate for the preparations") is defined by exact trial
functionals T_0..T_{q-1} on P_k, a node x, the rows L of the earlier signed stages (moments on
P_{k-1}), and three choices: the independent rows `picks` (ids), the pivot columns `cols` (D) and
the trial columns `cpicks` (D').  Given the choices, everything is a rational function of the data:
  wg = G_D L_D^{-1}, wm = M_D L_D^{-1};  C = [E; F] (residuals on the free columns);
  a_0 = 1, a_{D'} = -C_{D'}^{-1} C_0, other a = 0;  f = a T, g = a wg, m = a wm.
If L_D and C_{D'} are nonsingular over Q, the two predecessor identities hold over Q.  A rational
matrix whose reduction modulo a prime p is nonsingular (all entries p-integral) is nonsingular over Q.

`prep` evaluates this in a ring R (verify_gen.ModP or Ball): it chooses the pivots (selection mode,
R = ModP(1000000007), as the recipe does) or replays given choices, inverts the two square matrices
in R (fails if singular there) and checks the residual equations in R.
"""
from flint import nmod_mat, arb_mat, fmpq as Q


def rmat(R, rows):
    if hasattr(R, 'p'):
        return nmod_mat([[int(t) for t in r] for r in rows], R.p)
    return arb_mat(rows)


def rlist(M):
    return [[M[i, j] for j in range(M.ncols())] for i in range(M.nrows())]


def rinv(R, rows):
    M = rmat(R, rows)
    if hasattr(R, 'p'):
        return rlist(M.inv())          # raises ZeroDivisionError if singular mod p
    W = M.inv()
    assert all(t.is_finite() for r in rlist(W) for t in r), 'ball inverse failed'
    return rlist(W)


def rmul(R, a, b):
    if not a or not b or not b[0]:
        return [[R.zero] * (len(b[0]) if b else 0) for _ in a]
    return rlist(rmat(R, a) * rmat(R, b))


def pivots_mod(R, rows):
    """Pivot columns of the rref modulo R.p (greedy independent columns)."""
    if not rows or not rows[0]:
        return []
    M, rk = rmat(R, rows).rref()
    out = []
    for i in range(rk):
        out.append(next(j for j in range(M.ncols()) if int(M[i, j]) != 0))
    return out


def Jr(R, f):
    return [f[i + 1] * R(Q(1, i + 1)) for i in range(len(f) - 1)]


def tr(R, f, x):
    xr = R(x)
    return [f[i + 1] - xr * f[i] for i in range(len(f) - 1)]


def prep(R, rows, order, deg, k, x, T, choices=None):
    """rows: index -> moment list in R (length >= k); order: candidate indices in order; deg: index -> degree.
    T: trial functionals in R (each of length k+1).  Returns dict with f, g, m (lists over ids), a, choices."""
    ids_all = [j for j in order if deg[j] >= k - 1]
    S = [rows[j][:k] for j in ids_all]
    q = len(T)
    if choices is None:
        picks = pivots_mod(R, [list(c) for c in zip(*S)])
        L = [S[i] for i in picks]
        cols = pivots_mod(R, L)
    else:
        picks = [ids_all.index(j) for j in choices['ids']]
        L = [S[i] for i in picks]
        cols = choices['cols']
    ids = [ids_all[i] for i in picks]
    assert len(cols) == len(ids)
    Linv = rinv(R, [[r[c] for c in cols] for r in L])
    G = [Jr(R, t)[:k] for t in T]
    M = [tr(R, t, x)[:k] for t in T]
    wg = rmul(R, [[r[c] for c in cols] for r in G], Linv)
    wm = rmul(R, [[r[c] for c in cols] for r in M], Linv)
    free = [c for c in range(k) if c not in cols]
    a = [R.one] + [R.zero] * (q - 1)
    cpicks = []
    if free:
        wgL, wmL = rmul(R, wg, L), rmul(R, wm, L)
        E = [[G[t][c] - wgL[t][c] for c in free] for t in range(q)]
        F = [[M[t][c] - wmL[t][c] for c in free] for t in range(q)]
        C = [list(col) for col in zip(*[E[t] + F[t] for t in range(q)])]
        h = 2 * len(free)
        if choices is None:
            cpicks = [j + 1 for j in pivots_mod(R, [row[1:] for row in C])]
        else:
            cpicks = choices['cpicks']
        assert len(cpicks) == h, ('certificate: residual system not square/full', k, q, len(free), len(cpicks))
        CDinv = rinv(R, [[C[r][j] for j in cpicks] for r in range(h)])
        sol = rmul(R, CDinv, [[C[r][0]] for r in range(h)])
        for t, j in enumerate(cpicks):
            a[j] = -sol[t][0]
        for r in range(h):
            s = R.zero
            for j in range(q):
                s += C[r][j] * a[j]
            assert R.same(s, R.zero), 'residual equation fails'
    elif choices is not None:
        assert not choices['cpicks']
    f = []
    for j in range(k + 1):
        s = R.zero
        for t in range(q):
            s += a[t] * T[t][j]
        f.append(s)
    g, m = [], []
    for i in range(len(ids)):
        sg, sm = R.zero, R.zero
        for t in range(q):
            sg += a[t] * wg[t][i]
            sm += a[t] * wm[t][i]
        g.append((ids[i], sg))
        m.append((ids[i], sm))
    return {'f': f, 'g': g, 'm': m, 'a': a,
            'choices': {'ids': ids, 'cols': cols, 'cpicks': cpicks, 'free': free}}
