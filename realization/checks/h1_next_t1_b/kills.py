"""kills.py: exact random kill sequences over Q (rational nodes only) and the quantities at the first down stage.
Own code (check B); uses kx.py only."""
import random
from fractions import Fraction as Fr
import sympy as sp
import kx

csym = sp.Symbol('c')


def options(S, M, rng):
    """stage-functional spaces with history in span(M) that are not inside span(M).
    returns (list of (node, kind, basis of F_c), alg) where alg = True if an algebraic node would add something."""
    Mb = kx.span(M, S.m)
    r, facs, M0, M1 = S.special(Mb, rng)
    nc = S.m + len(Mb)
    opts = []
    alg = False
    while True:
        c = Fr(rng.randint(-10**6, 10**6), rng.randint(1, 10**6))
        if kx.rank(S.Mc(M0, M1, c), nc) == r:
            break
    Fs = S.stage_at(Mb, c, (M0, M1))
    if not kx.contains(Mb, Fs, S.m):
        opts.append((c, 'generic', Fs))
    for F in facs:
        if sp.Poly(F).degree() == 1:
            c0 = sp.solve(F.as_expr(), csym)[0]
            c0 = Fr(int(c0.p), int(c0.q))
            Fs = S.stage_at(Mb, c0, (M0, M1))
            if not kx.contains(Mb, Fs, S.m):
                opts.append((c0, 'special', Fs))
        else:
            Fs, _ = S.kron_kernel_f(M0, M1, F)
            if not kx.contains(Mb, Fs, S.m):
                alg = True
    return opts, alg, Mb


def down_part(S, Fs, M):
    """basis of {f in span Fs : R f in R(span M)}"""
    RM = [S.R(f) for f in M]
    cols = [S.R(f) for f in Fs] + [[-a for a in v] for v in RM]
    rows = [[cols[k][i] for k in range(len(cols))] for i in range(S.x)]
    N = kx.nullspace(rows, len(cols))
    out = [[sum((z[k] * Fs[k][i] for k in range(len(Fs))), Fr(0)) for i in range(S.m)] for z in N]
    return kx.span(out, S.m)


def rand_comb(basis, rng):
    v = [Fr(0)] * len(basis[0])
    for bv in basis:
        a = Fr(rng.randint(-5, 5))
        if a:
            v = [p + a * q for p, q in zip(v, bv)]
    return v


def pick(basis, Mb, m, rng):
    for _ in range(50):
        f = rand_comb(basis, rng)
        if any(f) and not kx.contains(Mb, [f], m):
            return f
    raise RuntimeError('no element outside span(M) found')


def random_kill(S, rng, mode):
    """mode: 'rand', 'down' (prefer down stages), 'new' (prefer new stages), 'mix'.
    returns dict with f list, nodes, kinds ('N' new / 'd' down), complete flag, alg flag"""
    M, nodes, kinds = [], [], []
    while len(M) < S.m:
        opts, alg, Mb = options(S, M, rng)
        if alg:
            return dict(f=M, nodes=nodes, kinds=kinds, complete=False, alg=True)
        if not opts:
            return dict(f=M, nodes=nodes, kinds=kinds, complete=False, alg=False)
        want = mode if mode != 'mix' else rng.choice(['down', 'new'])
        choice = None
        if want in ('down', 'new'):
            cand = []
            for c, kind, Fs in opts:
                Dp = down_part(S, Fs, M)
                hasdown = bool(Dp) and not kx.contains(Mb, Dp, S.m)
                hasnew = len(Dp) < len(Fs)
                if want == 'down' and hasdown:
                    cand.append((c, Dp))
                if want == 'new' and hasnew:
                    cand.append((c, Fs))
            if cand:
                choice = rng.choice(cand)
        if choice is None:
            c, kind, Fs = rng.choice(opts)
            choice = (c, Fs)
        c, basis = choice
        f = pick(basis, Mb, S.m, rng)
        isnew = S.Rrank(M + [f]) > S.Rrank(M)
        M.append(f)
        nodes.append(c)
        kinds.append('N' if isnew else 'd')
    return dict(f=M, nodes=nodes, kinds=kinds, complete=True, alg=False)


def first_down(S, seq):
    """quantities at the first down stage (n < x) of a sequence"""
    kinds = seq['kinds']
    if 'd' not in kinds:
        return None
    n = kinds.index('d')
    if n >= S.x:
        return dict(n=n, early=False)
    M = seq['f']
    U = S.kernel_W(M[:n])
    xp, bpp = kx.gap_of(U)
    res = dict(n=n, early=True, xp=xp, bpp=bpp, claimD=(n <= 2 * (S.b - bpp)))
    # Lemma A (iii) and the remark: Q = Q_1(U) inside W1; P' = Q^perp; f_(l) on Q for l <= n+1
    Q = kx.Q1(U)
    vals = [[S.ev(f, q) for q in Q] for f in M[:n + 1]]
    res['M_(n+1) vanishes on Q'] = all(v == 0 for row in vals for v in row)
    res['degU=degW'] = max(kx.deg(u) for u in U) == max(kx.deg(w) for w in S.W)
    res['ordU'] = min(kx.ordp(u) for u in U)
    res['ordW'] = min(kx.ordp(w) for w in S.W)
    # dim(P' cap K) with P' = Q^perp (functionals vanishing on Q): solve f(q) = 0, f(w) = 0
    rowsQ = [S.coords(q) for q in Q]
    Pp = kx.nullspace(rowsQ, S.m)
    PK = kx.nullspace(rowsQ + S.Rm, S.m)
    res['dimP'] = len(Pp)
    res['dimPK'] = len(PK)
    res['lam'] = len(kx.intersect(kx.span(M[:n], S.m), kx.nullspace(S.Sm, S.m), S.m)) if n else 0
    return res
