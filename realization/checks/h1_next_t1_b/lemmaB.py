"""lemmaB.py: exact test of the conclusions of h1_next Lemma B (b = 3, n = 4, down stage) on configurations
(W, U) (own code).  Lemma A (iii) (P = Q^perp, deg U = deg W) is part of the test."""
from fractions import Fraction as Fr
import kx, cfg

def polyspan(S, ps):
    return kx.span([kx.pad(p, S.L)[:S.L] for p in ps], S.L)

def test(S, U):
    out = {}
    L = S.L
    P, Q = cfg.P_of(S, U)
    Lam = kx.nullspace(S.Sm, S.m)
    K = kx.nullspace(S.Rm, S.m)
    out['dimLam'] = len(Lam)
    out['Lam_in_P'] = kx.contains(P, Lam, S.m)
    JW = [kx.pad(kx.J(w), L)[:L] for w in S.W]
    out['Q_in_JW'] = kx.contains(polyspan(S, JW), [kx.pad(q, L)[:L] for q in Q], L)
    DQ = [kx.pad(kx.Dp(q), L)[:L] for q in Q]
    out['DQ_in_W'] = kx.contains(S.W, DQ, L)
    out['degU=degW'] = max(kx.deg(u) for u in U) == max(kx.deg(w) for w in S.W)
    PK = kx.intersect(P, K, S.m)
    out['dimPK'] = len(PK)
    kap = PK[0]
    out['kappa_in_Lam'] = kx.contains(Lam, [kap], S.m)
    o = min(kx.ordp(w) for w in S.W); oU = min(kx.ordp(u) for u in U)
    out['ordU-ordW'] = oU - o
    WJW = polyspan(S, S.W + JW)
    out['W+JW=W1'] = len(WJW) == S.m
    WcJW = kx.intersect(S.W, polyspan(S, JW), L)
    if not out['kappa_in_Lam']:
        # subcase (I)
        S1, _ = S.step([], __import__('random').Random(3))
        out['I: Lam=S1'] = len(S1) == len(Lam) and kx.contains(S1, Lam, S.m)
        # R(a(P)) = S(P) (since R a = S); annihilator of DQ in W* has dim x - dim DQ
        SP = kx.span([S.S(p) for p in P], S.x)
        # functionals on W given by coordinates in the basis S.W (values on w_i); DQ elements in coordinates of W
        coordsW = lambda p: kx.nullspace  # placeholder (not used)
        # values of a W*-vector phi on y = sum z_i w_i: phi . z ; get z for each y in DQ
        Wb = S.W
        def wcoords(y):
            rows = [[Wb[i][j] for i in range(S.x)] + [-y[j]] for j in range(L)]
            N = kx.nullspace(rows, S.x + 1)
            N = [v for v in N if v[-1] != 0]
            v = N[0]; return [a / v[-1] for a in v[:-1]]
        Z = [wcoords(y) for y in DQ]
        ann = kx.nullspace(Z, S.x)  # phi with phi . z = 0 for all DQ
        out['I: dim S(P)'] = len(SP)
        out['I: R(a(P)) = ann(DQ)'] = len(SP) == len(ann) and kx.contains(kx.span(ann, S.x), SP, S.x)
        DQo = [y for y in kx.span(DQ, L)]
        # (DQ)_{>o}: elements of DQ with zero coefficient at t^o
        rows = [[y[o] for y in DQo]]
        N = kx.nullspace(rows, len(DQo))
        DQgt = kx.span([[sum((z[k] * DQo[k][j] for k in range(len(DQo))), Fr(0)) for j in range(L)] for z in N], L)
        out['I: W cap JW = (DQ)_>o'] = DQgt == kx.span(WcJW, L)
        tD2U = [kx.pad(kx.tmul(kx.Dp(kx.Dp(u))), L)[:L] for u in U]
        out['I: tD^2U in W'] = kx.contains(S.W, tD2U, L)
    else:
        out['II: Lam cap K = <kappa>'] = len(kx.intersect(Lam, K, S.m)) == 1
        out['II: dim(W+JW) = m-1'] = len(WJW) == S.m - 1
    return out
