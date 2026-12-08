"""The method of order 15 with 30 stages, built from the mathematical text (cert15/NOTES.md, Sections 2-4) over any number type N
(balls, prime fields).  Own code.  Every inequality that the proof needs goes through Rec.nz; every order and valuation that the
proof needs is asserted with integers; identities that hold by the proof go through Rec.zero (consistency test only).
Functionals on P_j: lists of the values at 1, t, ..., t^j.  Rows: dict {stage: value}; a missing stage is an exact 0."""
from fractions import Fraction as Q
from math import comb

INF = 99


class Rec:
    def __init__(self):
        self.nonzero, self.zeros = [], []

    def nz(self, x, label):
        if x.has0():
            raise ArithmeticError("not certified nonzero: " + label)
        self.nonzero.append((x.low(), label))
        return x

    def zero(self, x, label):
        if not x.has0() or x.up() > 1e-150 and x.up() != 1.0:
            raise ArithmeticError("should be 0: " + label)
        self.zeros.append((x.up() if x.up() != 1.0 else 0.0, label))


def lin(terms, N):
    """linear combination of rows"""
    r = {}
    for c, row in terms:
        for i, x in row.items():
            r[i] = r[i] + c * x if i in r else c * x
    return r


def span(fs, target, dim, rec, N, label):
    """coefficients c with sum c_i fs[i] = target on P_{dim-1}.  The pivots prove that the fs are independent; the equations that are
    not used as pivot rows hold by the proof (target lies in the span)."""
    n = len(fs)
    M = [[N.of(f[d]) for f in fs] + [N.of(target[d])] for d in range(dim)]
    assert n <= dim
    for k in range(n):
        best = max(range(k, dim), key=lambda i: M[i][k].low())
        M[k], M[best] = M[best], M[k]
        rec.nz(M[k][k], "pivot: " + label)
        iv = 1 / M[k][k]
        for i in range(k + 1, dim):
            f = M[i][k] * iv
            for j in range(k + 1, n + 1):
                M[i][j] = M[i][j] - f * M[k][j]
    for i in range(n, dim):
        rec.zero(M[i][n], "consistency: " + label)
    c = [None] * n
    for k in reversed(range(n)):
        s = M[k][n]
        for j in range(k + 1, n):
            s = s - M[k][j] * c[j]
        c[k] = s / M[k][k]
    return c


fJ = lambda nu: [nu[d + 1] * Q(1, d + 1) for d in range(len(nu) - 1)]                 # nu(J .)
fX = lambda nu, x: [nu[d + 1] - x * nu[d] for d in range(len(nu) - 1)]                # nu((t-x) .)
ap = lambda nu, f: sum((a * nu[i] for i, a in enumerate(f) if not (isinstance(a, int) and a == 0)), 0)


def pJ(f): return [0] + [x * Q(1, i + 1) for i, x in enumerate(f)]
def pt(f): return [0] + list(f)


def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] = r[i + j] + x * y
    return r


def powers(x, n, N):
    r = [N.of(1)]
    for _ in range(n):
        r.append(r[-1] * x)
    return r


class System:
    """stages with rows of given order and functional.  nonlinear=True: Lemma A of BUILD (z != 0, valuations); False: Lemma 1 of LOWER."""

    def __init__(self, N, rec, name, nonlinear):
        self.N, self.rec, self.name, self.nl = N, rec, name, nonlinear
        self.A, self.c, self.zt, self.v = [], [], [], []

    def combine(self, rows, coefs):
        return lin([(c, r[2]) for c, r in zip(coefs, rows)], self.N)

    def add(self, label, x, j, nu, gset, mset):
        """rows are tuples (order, functional, row).  mset = None: nu is the evaluation at x, m' = 0"""
        N, rec, lab = self.N, self.rec, f"{self.name} {label}"
        assert len(nu) == j + 1 and all(r[0] >= j - 1 for r in gset)
        g = self.combine(gset, span([r[1] for r in gset], fJ(nu), j, rec, N, lab + ", g"))
        s = len(self.A)
        mp = {}
        if mset is not None:
            assert all(r[0] >= j - 1 for r in mset)
            mp = self.combine(mset, [-c for c in span([r[1] for r in mset], fX(nu, x), j, rec, N, lab + ", m'")])
        m = {i: y / rec.nz(self.c[i] - x, f"{lab}: node minus node of stage {i+1}") for i, y in mp.items()}
        z = nu[0] + sum((y * self.zt[i] for i, y in m.items()), N.of(0))
        row = lin([(N.of(1), g)] + [(y, self.A[i]) for i, y in m.items()], N)
        if self.nl:
            assert all(2 * self.v[i] >= j + 1 for i in mp)                             # (R3) for m'
            rec.nz(z, lab + ": z")
            row = {i: y / z for i, y in row.items()}
            self.v.append(min([j + 1] + [self.v[i] for i in mp]))
            assert 2 * self.v[-1] >= j + 1                                             # (R3) for the new row
            r = lin([(-1, m)], N); r[s] = z
            self.zt.append(N.of(1))
        else:
            r = lin([(-1, m)], N); r[s] = N.of(1)
            self.zt.append(z)
        self.A.append(row); self.c.append(x)
        rec.zero(sum((y * self.zt[i] for i, y in row.items()), N.of(0)) - x * self.zt[s], lab + ": row sum")
        return (j, nu, r)


# ---------------------------------------------------------------- Cooper and Verner, order 8, 11 stages; pairs (x, y) = x + y sqrt 21
def cooper_verner():
    q = lambda a, b, d: (Q(a, d), Q(b, d))
    o = (Q(0), Q(0))
    A = [[],
         [q(1, 0, 2)],
         [q(1, 0, 4), q(1, 0, 4)],
         [q(1, 0, 7), q(-7, -3, 98), q(21, 5, 49)],
         [q(11, 1, 84), o, q(18, 4, 63), q(21, -1, 252)],
         [q(5, 1, 48), o, q(9, 1, 36), q(-231, 14, 360), q(63, -7, 80)],
         [q(10, -1, 42), o, q(-432, 92, 315), q(633, -145, 90), q(-504, 115, 70), q(63, -13, 35)],
         [q(1, 0, 14), o, o, o, q(14, -3, 126), q(13, -3, 63), q(1, 0, 9)],
         [q(1, 0, 32), o, o, o, q(91, -21, 576), q(11, 0, 72), q(-385, -75, 1152), q(63, 13, 128)],
         [q(1, 0, 14), o, o, o, q(1, 0, 9), q(-733, -147, 2205), q(515, 111, 504), q(-51, -11, 56), q(132, 28, 245)],
         [o, o, o, o, q(-42, 7, 18), q(-18, 28, 45), q(-273, -53, 72), q(301, 53, 72), q(28, -28, 45), q(49, -7, 18)]]
    b = [q(1, 0, 20), o, o, o, o, o, o, q(49, 0, 180), q(16, 0, 45), q(49, 0, 180), q(1, 0, 20)]
    c = [o, q(1, 0, 2), q(1, 0, 2), q(7, 1, 14), q(7, 1, 14), q(1, 0, 2), q(7, -1, 14), q(7, -1, 14), q(1, 0, 2), q(7, 1, 14), q(1, 0, 1)]
    return A, b, c


CV_V = [INF, 2, 3, 3, 4, 4, 4, 5, 5, 5, 5]          # valuations of the stage errors, recomputed in cv15.py


def first_part(N, rec, sqrt21, X1, X2, W, s1, nufree):
    """18 stages; returns the system and the rows that represent P_7^*"""
    of = N.of
    S = System(N, rec, "first", True)
    cv = lambda p: of(p[0]) + sqrt21 * p[1]
    A, b, c = cooper_verner()
    for r, x in zip(A, c):
        S.A.append({i: cv(p) for i, p in enumerate(r) if p != (0, 0)}); S.c.append(cv(x)); S.zt.append(of(1))
    S.v = list(CV_V)
    bs = {i: cv(p) for i, p in enumerate(b) if p != (0, 0)}
    assert all(S.v[i] >= 5 for i in bs)
    S.A.append(dict(bs)); S.c.append(of(1)); S.zt.append(of(1)); S.v.append(9)
    ev = lambda x, j: powers(x, j, N)
    integ = lambda x, j: [y * Q(1, d + 1) for d, y in enumerate(powers(x, j + 1, N)[1:])]
    mu = lambda i: (7 - i, [of(Q(1, d + i + 1)) for d in range(8 - i)],
                    lin([(of(1), {s: y * powers(S.c[s], i, N)[i] for s, y in bs.items()})], N))      # row b C^i
    E0 = (INF, [of(1)] + [of(0)] * 8, {0: of(1)})
    E1 = (8, ev(of(1), 8), {11: of(1)})
    q = [0, -1, 10, -30, 35, -14]                                       # t(1-t)(2t-1)(7t^2-7t+1), expanded by hand, tested here
    assert pmul(pmul([0, 1, -1], [-1, 2]), [1, -7, 7]) == q
    assert sum(q) == 0 and all(sum(Q(a, i + k + 1) for i, a in enumerate(q)) == 0 for k in range(3))
    Jq, JJq, Jtq, tq = pJ(q), pJ(pJ(q)), pJ(pt(q)), pt(q)
    # S: nu in P_6^*, given on 1, t, t^2, t^3; nu(q) = 1, nu(tq) = s1, nu(Jq) = 0.  Unknown nu_4, nu_5, nu_6
    nu = [of(x) for x in nufree] + solve3([[of(f[i]) if i < len(f) else of(0) for i in (4, 5, 6)] for f in (q, tq, Jq)],
                                           [r - ap(nufree, f[:4]) for r, f in ((of(1), q), (s1, tq), (of(0), Jq))], rec, N, "first nu")
    rS = S.add("S", s1, 6, nu, [E0, E1, mu(0), mu(1), mu(2)], [E0, E1, mu(0), mu(1), mu(2)])
    # T
    fs = [ev(X1, 7), integ(X1, 7), ev(W, 7)]
    tests = [Jq, JJq, Jtq]
    bb = solve3([[ap(f, u) for f in fs] for u in tests], [ap(integ(X2, 7), u) for u in tests], rec, N, "first b1 b2 b3")
    T = [a - bb[0] * f - bb[1] * g - bb[2] * h for a, f, g, h in zip(integ(X2, 7), *fs)]
    ts1q = [a - s1 * b_ for a, b_ in zip(tq, q + [0])]
    s2 = ap(T, pt(ts1q)) / rec.nz(ap(T, ts1q), "first T((t-s1)q)")
    low = [E0, E1, mu(0), mu(1), rS]
    rT = S.add("T", s2, 7, T, low, low)
    # H
    EW = ev(W, 7)
    cc = ap(integ(X1, 7), JJq) / rec.nz(ap(EW, JJq), "first E_W(JJq)")
    H = [a - cc * x for a, x in zip(integ(X1, 7), EW)]
    s3 = ap(H, pt(Jq)) / rec.nz(ap(H, Jq), "first H(Jq)")
    rH = S.add("H", s3, 7, H, low + [rT], low + [rT])
    rW = S.add("W", W, 7, EW, low + [rT, rH], None)
    assert S.v[15] == 8
    rX1 = S.add("X1", X1, 8, ev(X1, 8), [rH, rW], None)
    I1 = (7, integ(X1, 7), lin([(of(1), rH[2]), (cc, rW[2])], N))
    rX2 = S.add("X2", X2, 8, ev(X2, 8), [rT, rX1, I1, rW], None)
    assert S.v[16] == S.v[17] == 9 and len(S.A) == 18
    front = [E0, E1, mu(0), rT, rH, rW, rX1, rX2]
    assert all(r[0] >= 7 for r in front)
    B = []                                                             # B_d: coefficient of t^d on P_7
    for d in range(8):
        B.append(S.combine(front, span([r[1] for r in front], [of(int(i == d)) for i in range(8)], 8, rec, N, f"first front 7, d={d}")))
    return S, B


def solve3(M, rhs, rec, N, label):
    """square system"""
    n = len(M)
    return span([[M[i][j] for i in range(n)] for j in range(n)], rhs, n, rec, N, label)


def rk4(u, v):
    """4 stages, order 4, nodes 0, u, v, 1 (Fractions); tested in cv15.py"""
    b2 = (2 * v - 1) / (12 * u * (v - u) * (1 - u)); b3 = (1 - 2 * u) / (12 * v * (v - u) * (1 - v))
    b4 = Q(1, 2) + (2 * (u + v) - 3) / (12 * (1 - u) * (1 - v)); b1 = 1 - b2 - b3 - b4
    a32 = v * (v - u) / (2 * u * (1 - 2 * u)); D = 6 * u * v - 4 * (u + v) + 3
    a42 = (1 - u) * (u + v - 1 - (2 * v - 1) ** 2) / (2 * u * (v - u) * D); a43 = (1 - 2 * u) * (1 - u) * (1 - v) / (v * (v - u) * D)
    return [[], [u], [v - a32, a32], [1 - a42 - a43, a42, a43]], [b1, b2, b3, b4], [Q(0), u, v, Q(1)]


def second_part(N, rec, z, seed, Xc1, sg1):
    """13 stages of the linear system (variable s); returns it with rho, the null row, the coefficient rows of order 5"""
    of = N.of
    d, w, m1, m2, m3, X2, X3, X4 = z[:8]
    L = System(N, rec, "second", False)
    A, b, c = rk4(*seed)
    for r, x in zip(A + [b], c + [Q(1)]):
        L.A.append({i: d * y for i, y in enumerate(r) if y}); L.c.append(d * x); L.zt.append(of(1))
    E0 = (INF, [of(1)] + [of(0)] * 8, {0: of(1)})
    Ed = (4, powers(d, 4, N), {4: of(1)})
    Id = (3, [y * Q(1, i + 1) for i, y in enumerate(powers(d, 4, N)[1:])], dict(L.A[4]))
    pi = [0, of(1)]
    for m in (m1, m2, m3):
        pi = pmul(pi, [-m, of(1)])
    mom = [sum((pi[i] * Q(1, (i + k + 1) * comb(i + k, k)) for i in range(1, 5)), of(0)) for k in range(14)]     # psi(s^k)
    X = [None, Xc1, X2, X3, X4, 1 - w]
    p = [None] * 5 + [[of(1)]]
    for i in range(4, -1, -1):
        p[i] = pmul([-X[i + 1], of(1)], p[i + 1])                      # p_i = product of (s - X_u), u > i
    psip = lambda i, j: [sum((a * mom[k + e] for k, a in enumerate(p[i])), of(0)) for e in range(j + 1)]          # on P_j
    q = [0, d * d, -3 * d, of(2)]                                      # s(s-d)(2s-d)
    Jq, tq = pJ(q), pt(q)
    nu = [of(0), of(0)] + solve3([[of(f[i]) if i < len(f) else of(0) for i in (2, 3, 4)] for f in (q, tq, Jq)],
                                  [of(1), sg1, of(0)], rec, N, "second nu")
    rS = L.add("S", sg1, 4, nu, [E0, Ed, Id], [E0, Ed, Id])
    T = fJ(psip(1, 6))
    for u, lab in ((Jq, "Jq"), (pJ(Jq), "JJq"), (pJ(tq), "J(sq)")):
        rec.zero(ap(T, u), "second (A) " + lab)
    tsq = [a - sg1 * b_ for a, b_ in zip(tq, q + [0])]
    s2 = ap(T, pt(tsq)) / rec.nz(ap(T, tsq), "second T((s-sigma1)q)")
    rT = L.add("T", s2, 5, T, [E0, Ed, rS], [E0, Ed, rS])
    H = psip(0, 5)
    s3 = ap(H, pt(Jq)) / rec.nz(ap(H, Jq), "second H(Jq)")
    rH = L.add("H", s3, 5, H, [E0, Ed, rS, rT], [E0, Ed, rS, rT])
    ch = [rH]
    gs = [None, [rT], [E0, rT, rH], [E0, rT, rH], [E0, rT, rH], [E0, rT, rH]]
    for i in range(1, 6):                                              # chain: order 6, functional psi p_i
        g = gs[i] + (ch[1:min(i, 4)] if i > 1 else [])
        ch.append(L.add(f"chain {i}", X[i], 6, psip(i, 6), g, [ch[i - 1]]))
    full = [E0, rT, rH] + ch[1:4]
    Bt = [L.combine(full, span([r[1] for r in full], [of(int(i == e)) for i in range(6)], 6, rec, N, f"second front 5, d={e}"))
          for e in range(6)]
    # null row of order 6: f(0) = sum a_i psi(p_i f) on P_6
    a = span([r[1] for r in ch[1:]], [of(1)] + [of(0)] * 6, 7, rec, N, "second (D)")
    eps = lin([(of(1), E0[2])] + [(-x, r[2]) for x, r in zip(a, ch[1:])], N)
    n2 = len(L.A)
    assert n2 == 13
    last = rec.nz(eps[n2 - 1], "second last entry of the null row")
    eps = {i: y / last for i, y in eps.items()}
    return L, ch[5][2], eps, Bt, pi


def join(N, rec, S, B, L, rho, eps, Bt, pi, a, marks, order_of_marks):
    """Theorem F with m = 1, g' = 0.  marks: numbers m1, m2, m3; order_of_marks: the stages (0-based) of S at these marks.  tau = stage 16"""
    of = N.of
    A1 = [{i: a * y for i, y in r.items()} for r in S.A]
    xs = [of(0)] + list(marks)
    st = [0] + list(order_of_marks)
    for i in range(4):
        rec.zero(a * S.c[st[i]] - xs[i], "node of the mark")
        for k in range(i):
            rec.nz(xs[i] - xs[k], "marks distinct")
    # Y = y0 + sum_d t^{d+1} Yc[d+1] k ; the method scaled to [0, a]
    Yc = [{}]
    ia, pw = 1 / rec.nz(a, "scaling a"), of(1)
    for d in range(8):
        Yc.append({i: y * pw * Q(1, d + 1) for i, y in B[d].items()})
        pw = pw * ia
    at = lambda Pc, x: lin([(y, r) for y, r in zip(powers(x, len(Pc) - 1, N), Pc)], N)
    lag = []
    for i in range(4):
        f, den = [of(1)], of(1)
        for k in range(4):
            if k != i:
                f, den = pmul(f, [-xs[k], of(1)]), den * (xs[i] - xs[k])
        lag.append([y / den for y in f])
    cor = [lin([(of(1), A1[st[i]]), (of(-1), at(Yc, xs[i]))], N) for i in range(4)]
    Yc = [lin([(of(1), r)] + ([(lag[i][d], cor[i]) for i in range(1, 4)] if d < 4 else []), N) for d, r in enumerate(Yc)]
    dY = [lin([(of(d), Yc[d])], N) for d in range(1, 9)]
    Fv = [lin([(of(1), {st[i]: of(1)}), (of(-1), at(dY, xs[i]))], N) for i in range(4)]          # F(x_i) = k_i - Y'(x_i)
    Fp = [lin([(lag[i][d], Fv[i]) for i in range(4)], N) for d in range(4)]                      # interpolant, degree 3
    JF = [{}] + [lin([(of(Q(1, d + 1)), Fp[d])], N) for d in range(4)]
    n2 = len(L.A)
    wt = [[of(Q(1, (i + e + 1) * comb(i + e, e))) for i in range(5)] for e in range(6)]          # <(1-t)^e t^i>
    JFm = [lin(list(zip(wt[e], JF)), N) for e in range(6)]                                       # <(1-t)^e J F_pi>
    rows = [dict(r) for r in A1]                                                                 # the new method
    index, G, eta1 = [], [], None
    for s in range(n2):
        o = n2 - 1 - s                                                                           # stage of the linear system
        x = 1 - L.c[o]
        pv = ap([of(1)] + powers(x, 4, N)[1:], pi)
        z = rec.nz(rho[o], f"rho at stage {o+1}") / rec.nz(pv, f"pi at stage {o+1}")             # (H3), first case, for every stage
        src = [(Bt[e][o], JFm[e]) for e in range(6) if o in Bt[e]]
        src += [(L.A[n2 - 1 - i][o], G[i]) for i in range(s) if o in L.A[n2 - 1 - i]]            # A2[s][i] = At[rev i][rev s]
        Yx = at(Yc, x)
        if s == 0:
            me = 15
            assert S.v[me] == 8
            rec.zero(a * S.c[me] - x, "node of tau")
            eta1 = lin([(z, A1[me]), (-z, Yx)] + [(-y, r) for y, r in src], N)
        else:
            w = lin(src + [(eps[o], eta1)], N) if o in eps else lin(src, N)
            me = len(rows)
            rows.append(lin([(of(1), Yx), (1 / z, w)], N))
            rec.zero(sum(rows[-1].values(), of(0)) - x, "row sum of the new stage")
        index.append(me)
        G.append(lin([(z, {me: of(1)}), (-z, at(dY, x)), (-z, at(Fp, x))], N))
    b = lin([(of(1), at(Yc, of(1)))] + [(of(Q(1, d + 1)), Fp[d]) for d in range(4)] + [(L.zt[n2 - 1 - s], G[s]) for s in range(n2)], N)
    for i, r in enumerate(rows):
        assert all(k < i for k in r)
    return rows, b, index


def build(N, sqrt21, z, par, rec=None):
    """z: the first 8 unknowns; par: s1, nufree, seed, X1, sigma1, roles (a = marks[roles[0]], aX1 = marks[roles[1]], aX2 = marks[roles[2]])"""
    rec = rec or Rec()
    of = N.of
    mk = list(z[2:5])
    ro = par["roles"]
    a = mk[ro[0]]
    rec.nz(a, "scaling a")
    S, B = first_part(N, rec, sqrt21, mk[ro[1]] / a, mk[ro[2]] / a, z[1] / a, of(par["s1"]), [of(x) for x in par["nu"]])
    L, rho, eps, Bt, pi = second_part(N, rec, z, par["seed"], of(par["X1"]), of(par["sigma1"]))
    where = [None] * 3
    for r, stg in zip(ro, (11, 16, 17)):
        where[r] = stg
    rows, b, index = join(N, rec, S, B, L, rho, eps, Bt, pi, a, mk, where)
    return rows, b, rec, (S, L, rho, eps)


PAR = dict(roles=[2, 1, 0], s1=Q(57, 100), nu=[Q(1), Q(1, 2), Q(1, 3), Q(1, 4)], seed=(Q(35, 100), Q(89, 100)), X1=Q(9, 100), sigma1=Q(98, 100))
