"""Construction of the distinct-node play with d_7 = 10 (and its extension d_8 = 13), field-generic.

Pattern (stage: order H, levels cut [L, H]) of the F_q plays (../relaxed_games/NOTES.md, Section 2):
  1: (7,[0,7]) node 0, nu = ev_0;  2: [1,1]; 3: [2,2]; 4: [2,3]; 5: [3,3]; 6: [3,4]; 7: [4,4]; 8: [4,5]; 9: [4,5];
  10: [5,6] at a node y special at level 6;  11: [5,6];  12: [6,7] at a node z special at level 7;
  13: [5,7]; 14: [6,7]; 15: [6,7]; 16-18: [7,7].
For k = 8: stage 1 has order 8, stages 2-14 as above, then stages of order 8: [7,8], [6,8], [7,8], [8,8], [7,8], [8,8] x 3.

Design of stages 8-10 (as in ../relaxed_games/exact.py): after stage 7 fix the node y of stage 10 and Fy = T_y(U_5);
stage 8 generic; h = c1 + p c2 with c1, c2 spanning {h in Fy : nu8(h) = nu8(D_y h) = 0}; the node x9 of stage 9 is the root of
a determinant linear in x9, so that nu9 kills W_x9(5), h and D_y h.  Then h lies in T_y(U_5) after stage 9, so y is special at
level 6.  Stage 11 (node x11) is generic.  The special nodes z at level 7 after stage 11 are the roots of a cubic det N(z),
with known roots 0 and x11; z is the third root.  The cut of stage 12 is [6,7] iff C = nu_z(f) = 0, where f spans U_5 and
nu_z (with nu_z(1) = 0) kills W_z(7).  C depends on p; the construction solves C(p) = 0.
"""
import random
from flint import fmpq, fmpq_poly
from gengine import GState, rank, nullspace, det, dot, coords

PAT7 = [(7, 0), (1, 1), (2, 2), (3, 2), (3, 3), (4, 3), (4, 4), (5, 4), (5, 4), (6, 5), (6, 5), (7, 6), (7, 5), (7, 6), (7, 6),
        (7, 7), (7, 7), (7, 7)]
PAT8 = [(8, 0)] + PAT7[1:14] + [(8, 7), (8, 6), (8, 7), (8, 8), (8, 7), (8, 8), (8, 8), (8, 8)]


def rand_node(F, rnd):
    if hasattr(F, 'q'):
        return F.c(rnd.randrange(1, F.q))
    return F.c(rnd.choice([-1, 1]) * rnd.randint(1, 60), rnd.randint(1, 7))


def generic_move(S, H, L, rnd, node=None, tries=50):
    """random node (or the given one) and random small-integer combination of the functionals killing W_x(H) + U_(L-1);
    accepted only if the cut is exactly [L, H]. Returns the new state or None."""
    F = S.F
    for _ in range(tries):
        x = node if node is not None else rand_node(F, rnd)
        if F.iszero(x) or S.isused(x):
            if node is not None:
                return None
            continue
        rows = S.W(H, x) + (S.U[L - 1] if L >= 1 else [])
        A = S.ann(rows, H)
        if A:
            for _ in range(10):
                co = [F.c(rnd.randint(-5, 5)) for _ in A]
                nu = [dot(F, co, [a[i] for a in A]) for i in range(S.k + 1)]
                if any(not F.iszero(dot(F, r, nu)) for r in S.U[L]):
                    T = S.copy()
                    if T.apply(x, H, nu, check=False) == L:
                        return T
        if node is not None:
            return None
    return None


def opening(k, F, rnd, pat):
    """stages 1-8 generic (stage 1: node 0, nu = ev_0), y and Fy = T_y(U_5) chosen after stage 7."""
    S = GState(k, F)
    S.apply(F.zero, pat[0][0], [F.one] + [F.zero] * k)
    for (H, L) in pat[1:7]:
        S = generic_move(S, H, L, rnd)
        assert S is not None
    y = rand_node(F, rnd)
    while S.isused(y):
        y = rand_node(F, rnd)
    Fy = S.T(5, y)
    assert len(Fy) == 4, ('dim T_y(U_5) after stage 7', len(Fy))
    S = generic_move(S, 5, 4, rnd)
    assert S is not None and not S.isused(y)
    nu8 = S.moves[-1][2]
    rows = [[dot(F, nu8, f) for f in Fy], [dot(F, nu8, S.Dl(f, y)) for f in Fy]]
    N = nullspace(F, rows, len(Fy))
    assert len(N) == 2, ('family of h', len(N))
    c1 = [dot(F, N[0], [f[m] for f in Fy]) for m in range(k + 1)]
    c2 = [dot(F, N[1], [f[m] for f in Fy]) for m in range(k + 1)]
    S.check_closure()
    return S, y, c1, c2


def stage9(S, h, y):
    """node x9 = root of det[c(Ju); c((t-x)u); c(h); c(D_y h)] (linear in x); functional killing W_x9(5), h, D_y h; cut [4,5]."""
    F = S.F
    assert len(S.U[4]) == 1 and not S.U[3] and len(S.U[5]) == 4
    B = S.U[5]
    u = S.U[4][0]
    Dh = S.Dl(h, y)
    cJ, ct, cu, ch, cD = (coords(F, B, w) for w in (S.J(u), S.tm(u, F.zero), u, h, Dh))
    d0 = det(F, [cJ, ct, ch, cD])
    d1 = det(F, [cJ, cu, ch, cD])
    assert not F.iszero(d1), 'determinant not linear in x9'
    x9 = d0 / d1
    A = S.ann(S.W(5, x9) + [h, Dh], 5)
    for nu in A:
        if any(not F.iszero(dot(F, r, nu)) for r in S.U[5]):
            T = S.copy()
            assert T.apply(x9, 5, nu, check=False) == 4, 'stage 9 does not cut [4,5]'
            return T
    raise AssertionError('stage 9: no functional')


def stage_unique(S, x, H, L, extra=()):
    """the functional killing W_x(H) + U_(L-1) + extra and cutting U_H (unique up to scale modulo U_H's annihilator)."""
    F = S.F
    rows = S.W(H, x) + (S.U[L - 1] if L >= 1 else []) + list(extra)
    A = S.ann(rows, H)
    good = [nu for nu in A if any(not F.iszero(dot(F, r, nu)) for r in S.U[H])]
    assert good, 'no functional'
    T = S.copy()
    Lr = T.apply(x, H, good[0], check=False)
    return T, Lr


def interp(F, xs, ys):
    """coefficients (low to high) of the polynomial through (xs, ys)."""
    n = len(xs)
    coef = [F.zero] * n
    for i in range(n):
        basis = [F.one]
        den = F.one
        for j in range(n):
            if j == i:
                continue
            basis = [F.zero] + basis
            for m in range(len(basis) - 1):
                basis[m] = basis[m] - xs[j] * basis[m + 1]
            den = den * (xs[i] - xs[j])
        f = ys[i] / den
        for m in range(n):
            coef[m] = coef[m] + f * basis[m]
    return coef


def pdivlin(F, c, r):
    """divide sum c[m] z^m by (z - r); returns (quotient, remainder)."""
    n = len(c) - 1
    qt = [F.zero] * n
    acc = F.zero
    for m in range(n, 0, -1):
        acc = c[m] + acc * r if m < n else c[m]
        qt[m - 1] = acc
    rem = c[0] + acc * r
    return qt, rem


def special_z(S, x11):
    """the special node z at level 7 after stage 11 other than 0 and x11 (third root of the cubic det N(z))."""
    F, k = S.F, S.k
    A6 = S.U[6]
    assert len(A6) == 4 and len(S.U[5]) == 1
    Phi = S.ann(A6, 6)
    assert len(Phi) == 3
    f = S.U[5][0]
    kv = coords(F, A6, S.J(f))
    i0 = next(i for i in range(4) if not F.iszero(kv[i]))
    cols = [i for i in range(4) if i != i0]

    def detN(z):
        img = [S.Dl(a, z) for a in A6]
        return det(F, [[dot(F, ph, img[i]) for i in cols] for ph in Phi])
    xs = [F.c(v) for v in (1, 2, 3, 5)]
    c = interp(F, xs, [detN(z) for z in xs])
    assert not F.iszero(c[3]), 'det N(z) is not cubic'
    assert F.iszero(c[0]), 'z = 0 is not a root of det N'
    q1, r1 = pdivlin(F, c, x11)
    assert F.iszero(r1), 'x11 is not a root of det N'
    # q1 = c[1..3]/z ... divide by z: q1 is quadratic; remove the root 0
    q2, r2 = pdivlin(F, q1, F.zero)
    assert F.iszero(r2)
    z = -q2[0] / q2[1]
    return z, f


def cond_C(S, z, f):
    """C = nu_z(f), nu_z the functional on P_7 with nu_z(1) = 0 killing W_z(7) (asserted unique up to scale)."""
    F, k = S.F, S.k
    one = [F.one] + [F.zero] * k
    A = S.ann(S.W(7, z) + [one], 7)
    assert len(A) == 1, ('annihilator of W_z(7) + 1 has dimension', len(A))
    return dot(F, A[0], f), A[0]


def middle(S8, y, h, x11):
    """stages 9-11 from the state after stage 8; returns (state after 11, z, f, C, nu_z)."""
    S = stage9(S8, h, y)
    S, L = stage_unique(S, y, 6, 5)
    assert L == 5, ('stage 10 cut', L)
    S, L = stage_unique(S, x11, 6, 5)
    assert L == 5, ('stage 11 cut', L)
    z, f = special_z(S, x11)
    C, nuz = cond_C(S, z, f)
    return S, z, f, C, nuz


def finish(S, pat, start, rnd):
    """generic stages start.. of the pattern (0-based index); returns the final state."""
    for i in range(start, len(pat)):
        H, L = pat[i]
        T = generic_move(S, H, L, rnd)
        assert T is not None, 'generic stage %d (%d,[%d,%d]) failed; u = %s' % (i + 1, H, L, H, S.u())
        S = T
    return S
