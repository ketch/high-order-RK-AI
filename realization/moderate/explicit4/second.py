"""Second (reversed) part with w = 4: the reduced equations in high precision, refinement, and the stages.
Notation as in ../explicit/NOTES.md, Sections 5 and 8. Functionals are lists of moments (values on 1, t, t^2, ...),
polynomials are coefficient lists. No functional is normalized here:
  P0 = psi p_0, P1 = psi p_1 J, P2 = psi p_2 J + zeta psi p_1, T1 = P2 + c0 P1 + c1 P0.
v = [a, d, x_1..x_I, s1..s5, h, zeta, c0, c1] and, for K = 9, the three marks divided by a."""
import sys; sys.dont_write_bytecode = True
from real import *

SEED = {7: 6, 8: 8, 9: 10, 10: 12}                       # e -> order of the seed
LN = 24                                          # number of moments kept

def pmul(u, w):
    r = [mpf(0)] * (len(u) + len(w) - 1)
    for i, a in enumerate(u):
        for j, b in enumerate(w): r[i + j] += a * b
    return r

def seed_functionals(q, j):
    """functionals on P_j of the rows of order >= j of a method of order q and its endpoint"""
    f = [E_(0, j + 1)] + ([E_(1, j + 1)] if j <= q else [])
    return f + [[mpf(1) / (d + i + 1) for d in range(j + 1)] for i in range(q - j)]

def seedU(q, j): return null(seed_functionals(q, j), j + 1)

def padd(u, w, c=1):
    n = max(len(u), len(w)); return [(u[i] if i < len(u) else mpf(0)) + c * (w[i] if i < len(w) else mpf(0)) for i in range(n)]

def cut(L, f):
    """basis of the elements of span(L) killed by f (pivot: largest value)"""
    v = [app(f, u) for u in L]; p = max(range(len(L)), key=lambda i: abs(v[i])); assert abs(v[p]) > TOL(), "functional vanishes on the space"
    return [padd(L[i], L[p], -v[i] / v[p]) for i in range(len(L)) if i != p]

class Par:
    """unpacked parameters and the functionals psi p_i"""
    def __init__(s, v, e, I, mk):
        s.a, s.d = v[0], v[1]; s.x = list(v[2:2 + I]); s.s = list(v[2 + I:7 + I]); s.h, s.zeta, s.c0, s.c1 = v[7 + I:11 + I]
        s.mk = list(v[11 + I:]) if len(v) > 11 + I else list(mk); s.e, s.I = e, I
        s.marks = [mpf(0), s.a] + [s.a * m for m in s.mk]
        w = [mpf(1)]
        for m in s.marks: w = pmul(w, [1 - m, -s.d])           # pi(1 - d tau)
        R = 1 / s.d; n = LN
        s.psi = [None] * (I + 1)
        for i in range(I, -1, -1):
            s.psi[i] = [mp.fsum(c * R ** (k + j + 1) / (k + j + 1) for j, c in enumerate(w)) for k in range(n)]
            if i: w = pmul(w, [-s.x[i - 1], mpf(1)])           # p_{i-1} = (t - x_i) p_i
        s.P0 = s.psi[0]; s.P1 = fJ(s.psi[1]); s.Q2 = fJ(s.psi[2])

def T1_of(P): return lin((1, P.Q2), (P.zeta, P.psi[1]), (P.c0, P.P1), (P.c1, P.P0))

def residual(v, e, I, mk, br, q, U0, detail=False):
    P = Par(v, e, I, mk); s = P.s; T1 = T1_of(P); T2 = P.P1 if br == 0 else P.P0; r = []
    Jq = J(q); b = tx(q, s[0]); E = [J(Jq), tx(Jq, s[2]), padd(tx(b, s[1]), Jq, P.h)]
    for k in range(3): r += [app(T1, J(E[k])) if k != 1 else app(T1, E[0]), app(T1, tx(E[k], s[3]))]
    Q = cut(E, T1)
    for u in Q: r += [app(T2, J(u)), app(T2, tx(u, s[4]))]
    u = cut(Q, T2)[0]; T3 = P.P0 if br == 0 else P.P1
    if br == 1: r.append(app(P.P1, J(u)))
    L = U0
    for f in (P.P0, P.P1, T1, P.psi[1], P.psi[2]): L = cut(L, f)
    r += [app(fJ(P.psi[3]), L[0]), app(fJ(P.psi[3]), L[1])]; L = cut(L, P.psi[3]); r.append(app(fJ(P.psi[4]), L[0]))
    if detail:
        s6 = app(T3, [mpf(0)] + u) / app(T3, u) if br == 0 else P.x[0]
        return r, P, T1, T2, T3, s6
    return r

def lsq(M, b):
    """least squares by the normal equations (high precision)"""
    n = len(M[0]); A = mp.matrix(n, n); y = mp.matrix(n, 1)
    for i in range(n):
        for j in range(n): A[i, j] = mp.fsum(r[i] * r[j] for r in M)
        y[i] = mp.fsum(r[i] * t for r, t in zip(M, b))
    return list(mp.lu_solve(A, y))

def start(line, e, I, br, q, marks=None):
    """starting values from a line of candidates/red7b_*.jsonl: h, zeta, c0, c1 are recomputed for the functionals used here"""
    v = [mpf(x) for x in line['v']]; mk = [mpf(x) for x in (marks or line['mk'])]
    if len(v) == 11 + I and line['K'] in (6, 9): v = v + mk
    P = Par(v, e, I, mk); s = P.s; Jq = J(q); b = tx(q, s[0]); E = [J(Jq), tx(Jq, s[2])]
    F = [J(E[0]), tx(E[0], s[3]), E[0], tx(E[1], s[3])]
    M = [[app(P.psi[1], f), app(P.P1, f), app(P.P0, f)] for f in F]; y = [-app(P.Q2, f) for f in F]
    sc = [max(abs(c) for c in r) for r in M]; z = lsq([[c / k for c in r] for r, k in zip(M, sc)], [c / k for c, k in zip(y, sc)])
    I0 = 7 + I; v[I0 + 1], v[I0 + 2], v[I0 + 3] = z; P = Par(v, e, I, mk); T1 = T1_of(P); g = tx(b, s[1])
    M = [[app(T1, J(Jq))], [app(T1, tx(Jq, s[3]))]]; y = [-app(T1, J(g)), -app(T1, tx(g, s[3]))]; v[I0] = lsq(M, y)[0]
    return v, mk

def newton(fun, v, fixed=(), it=30, goal=None, verbose=True, scale=None):
    """Newton's method with the step of least norm in the free unknowns; numerical derivatives with step 10^(-dps/2)"""
    v = list(v); free = [k for k in range(len(v)) if k not in fixed]; hh = mpf(10) ** (-mp.mp.dps // 2); goal = goal or mpf(10) ** (-mp.mp.dps + 30); last = None
    for n in range(it):
        r = fun(v); sc = None; cols = []
        for k in free: w = list(v); w[k] += hh; rw = fun(w); cols.append([(x - y) / hh for x, y in zip(rw, r)])
        sc = [1 / mp.sqrt(mp.fsum(c[i] ** 2 for c in cols)) for i in range(len(r))]
        R = [x * y for x, y in zip(r, sc)]; m = len(r); G = mp.matrix(m, m)
        for i in range(m):
            for j in range(i + 1): G[i, j] = G[j, i] = mp.fsum(c[i] * c[j] for c in cols) * sc[i] * sc[j]
        y = mp.lu_solve(G, mp.matrix([-x for x in R])); st = [mp.fsum(c[i] * sc[i] * y[i] for i in range(m)) for c in cols]; big = max(abs(x) for x in st)
        if verbose: print("  newton", n, "residual %s step %s" % (mp.nstr(max(map(abs, R)), 3), mp.nstr(big, 3)), flush=True)
        f = mpf(1) if big < mpf('0.05') else mpf('0.05') / big
        for k, x in zip(free, st): v[k] += f * x
        if big < goal: return v
    raise RuntimeError("Newton did not converge")
