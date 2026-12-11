"""cfg.py: exact test of the configuration "first block of n new stages (R injective) followed by a down stage, with
W(n) = U" (h1_next Section 4, h1_t1), own code (check B).

By h1_next Lemma A (iii) (re-proved in CHECK.md), when b'' = b - 1 every such block has M_(n+1) = P := Q_1(U)^perp.
The search below does not rely on this: it builds sequences of stage functionals (exact, rational nodes) restricted
to P, and then checks independently that (a) each f_i is a stage functional at its node with history in M_(i-1)
(recomputed from scratch), (b) R is injective on M_n, (c) f_(n+1) is down, (d) W cap ker f_1..f_n = U.
Also computes kappa (spanning P cap K), whether kappa vanishes on tW (R1), dim S_2 and whether S_2 = P (R2),
and the exact closure (killability)."""
import random, itertools
from fractions import Fraction as Fr
import sympy as sp
import kx, kills


def P_of(S, U):
    Q = kx.Q1(U)
    rowsQ = [S.coords(q) for q in Q]
    return kx.nullspace(rowsQ, S.m), Q


def opts_in(S, M, P, rng):
    """for each node (rational) the space F_c(M) cap P, if not inside span(M)"""
    opts, alg, Mb = kills.options(S, M, rng)
    out = []
    for c, kind, Fs in opts:
        I = kx.intersect(Fs, P, S.m)
        if I and not kx.contains(Mb, I, S.m):
            out.append((c, kind, I))
    return out, alg, Mb


def is_stage(S, f, c, Mprev):
    """independent check: f in E_c and S f = R g for some g in span(Mprev) cap G_c"""
    if any(a - c * b for a, b in zip(S.T(f), S.R(f))):
        return False
    # unknowns y: S f = R(sum y_j m_j), (S + T - cR)(sum y_j m_j) = 0
    s = len(Mprev)
    if s == 0:
        return not any(S.S(f))
    rows, rhs = [], []
    Sf = S.S(f)
    for i in range(S.x):
        rows.append([kx.dot(S.Rm[i], mj) for mj in Mprev]); rhs.append(Sf[i])
        rows.append([kx.dot(S.STm[i], mj) - c * kx.dot(S.Rm[i], mj) for mj in Mprev]); rhs.append(Fr(0))
    aug = [r + [v] for r, v in zip(rows, rhs)]
    return kx.rank(rows, s) == kx.rank(aug, s + 1)


def find_block(S, U, n, rng, tries=20, nodes=None):
    """DFS over node choices for n new stages inside P then a down stage inside P.
    nodes: optional prescribed node list of length n + 1."""
    P, Q = P_of(S, U)
    found = []

    def rec(M, nd):
        if found:
            return
        k = len(M)
        opts, alg, Mb = opts_in(S, M, P, rng)
        if k < n:
            for c, kind, I in opts:
                if nodes is not None and c != nodes[k]:
                    continue
                # a new element: R f not in R(M)
                Dp = kills.down_part(S, I, M)
                if len(Dp) == len(I):
                    continue
                for _ in range(3):
                    f = kills.rand_comb(I, rng)
                    if S.Rrank(M + [f]) == k + 1:
                        rec(M + [f], nd + [c])
                        break
                if found:
                    return
        else:
            for c, kind, I in opts:
                if nodes is not None and c != nodes[k]:
                    continue
                Dp = kills.down_part(S, I, M)
                if Dp and not kx.contains(Mb, Dp, S.m):
                    f = kills.pick(Dp, Mb, S.m, rng)
                    found.append((M + [f], nd + [c]))
                    return
    rec([], [])
    if not found:
        return None
    M, nd = found[0]
    # independent verification
    ok_stage = all(is_stage(S, M[i], nd[i], M[:i]) for i in range(n + 1))
    ok_inj = S.Rrank(M[:n]) == n
    ok_down = S.Rrank(M) == n
    Un = S.kernel_W(M[:n])
    L = max(len(p) for p in Un + U)
    ok_U = len(Un) == len(U) and kx.contains(kx.span([kx.pad(p, L) for p in Un], L), [kx.pad(p, L) for p in U], L)
    return dict(M=M, nodes=nd, ok_stage=ok_stage, ok_inj=ok_inj, ok_down=ok_down, ok_U=ok_U, P=P, Q=Q)


def r1_r2(S, U, rng, closure=True):
    """kappa spanning P cap K; (R1) kappa vanishes on tW; (R2) S_2 = P; closure"""
    P, Q = P_of(S, U)
    rowsQ = [S.coords(q) for q in Q]
    PK = kx.nullspace(rowsQ + S.Rm, S.m)
    res = dict(dimP=len(P), dimPK=len(PK))
    if len(PK) == 1:
        kap = PK[0]
        res['R1'] = not any(S.T(kap))
    S1, _ = S.step([], rng)
    S2, _ = S.step(S1, rng)
    res['dimS1'], res['dimS2'] = len(S1), len(S2)
    res['R2'] = len(S2) == len(P) and kx.contains(S2, P, S.m)
    res['P_in_S2'] = kx.contains(S2, P, S.m)
    if closure:
        dims, V, infos = S.closure(rng)
        res['levels'] = dims
        res['killable'] = (dims[-1] if dims else 0) == S.m
    return res
