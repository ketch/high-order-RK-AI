"""Tests of Lemma Red and Lemma Rank (analysis/proof/NOTES.md Secs. 1-2), proof checker 2026-12-04.

Part 1 (exact, Fractions): Lemma Red's deletion formulas on constructed reducible tableaux:
    b'^T w' c' = b^T w c for all words of length <= 8, c' = A' 1, A' strictly lower triangular.
Part 2 (exact, sympy): the (6,6) rational witness (analysis/moments/witness_66_234.py), weight r cubic:
    the adjoint identity u_w^T v c = int w*(r) (v.t); Lemma Rank's objects for k = 1, j = 1; and where the
    moment vectors of rho(K) fall in the (5,5) classification (FINDINGS 21).
Part 3 (numerical): spine solutions Sp_n(p,s) from ~/rk_lowerbound/cs_out (copied to a local folder given
    as argv[1]): irreducibility, the adjoint identity, every step of the proof of Lemma Rank for all valid
    (k, j), and D(1)_n (P delta = 0) on Sp_n(6,7) (NOTES Sec. 2a/2b consequence).
usage: python check_red_rank.py <folder with sol_p*_s*_n*_*.npy>
"""
import itertools, math, sys, glob, os, random
from fractions import Fraction as F
import numpy as np

# ---------------------------------------------------------------- words
def words(L):
    for l in range(L + 1):
        yield from itertools.product("AC", repeat=l)

def wvec(w, A, c):
    """w = Z_1...Z_l applied to c: Z_l acts first."""
    v = list(c)
    s = len(c)
    for z in reversed(w):
        if z == "A":
            v = [sum(A[i][j] * v[j] for j in range(s)) for i in range(s)]
        else:
            v = [c[i] * v[i] for i in range(s)]
    return v

# ---------------------------------------------------------------- Part 1: Lemma Red, exact
def lemma_red_delete(A, b, c, u):
    """Apply the deletion of NOTES Sec. 1 literally. u indexed by stages 2..s (u[0] <-> stage 2).
    Returns (A', b', c', kept stages) with stages numbered 1..s (0-based internally)."""
    s = len(c)
    uu = [F(0)] + list(u)                    # 0-based stage index i <-> stage i+1
    m = max(i for i in range(s) if uu[i] != 0)
    kap = {j: -uu[j] / uu[m] for j in range(1, m)}
    keep = [i for i in range(s) if i != m]
    Ap = [[F(0)] * s for _ in range(s)]
    for i in range(s):
        for j in range(1, s):
            if j == m:
                continue
            Ap[i][j] = A[i][j] + (A[i][m] * kap[j] if (i > m and j < m) else 0)
    for i in range(s):
        Ap[i][0] = c[i] - sum(Ap[i][j] for j in range(1, s) if j != m)
    bp = [b[j] + (b[m] * kap[j] if 1 <= j < m else 0) for j in range(s)]
    A2 = [[Ap[i][j] for j in keep] for i in keep]
    b2 = [bp[j] for j in keep]
    c2 = [c[i] for i in keep]
    return A2, b2, c2, m

def nullvec_left(vecs, dim):
    """a nonzero u (length dim) with u^T v = 0 for all v in vecs (exact, via sympy)."""
    import sympy as sp
    Mx = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in v] for v in vecs])
    ns = Mx.nullspace()
    return [[F(int(sp.fraction(x)[0]), int(sp.fraction(x)[1])) for x in n] for n in ns], Mx.rank()

def part1():
    rnd = random.Random(1)
    R = lambda: F(rnd.randint(-9, 9), rnd.randint(1, 7))
    results = []
    for trial in range(6):
        s = 7
        A = [[F(0)] * s for _ in range(s)]
        for i in range(1, s):
            for j in range(i):
                A[i][j] = R()
        if trial < 4:
            # stages 3,4 (0-based 2,3) with equal c; stage 5 (0-based 4) = k3 row3 + k4 row4, k3 + k4 = 1
            A[3][0] += sum(A[2]) - sum(A[3])          # c_4 = c_3
            k3 = R(); k4 = 1 - k3
            A[4] = [k3 * A[2][j] + k4 * A[3][j] for j in range(s)]
        elif trial == 4:
            A[1][0] = F(0)                            # c_2 = 0: every wc vanishes at stage 2 (m = 2 case)
        else:
            A[3] = list(A[2]); A[3][2] = F(0)         # stage 4 = copy of stage 3 (row of stage 3 has no entry in col 3)
        c = [sum(row) for row in A]
        b = [R() for _ in range(s)]
        vecs = [wvec(w, A, c)[1:] for w in words(s - 2)]
        ns, rk = nullvec_left(vecs, s - 1)
        if not ns:
            results.append((trial, "irreducible (rank %d), skipped" % rk)); continue
        u = ns[-1]
        A2, b2, c2, m = lemma_red_delete(A, b, c, u)
        ok_tri = all(A2[i][j] == 0 for i in range(s - 1) for j in range(i, s - 1))
        ok_c = all(sum(A2[i]) == c2[i] for i in range(s - 1))
        ok_w = all(sum(bi * vi for bi, vi in zip(b, wvec(w, A, c))) ==
                   sum(bi * vi for bi, vi in zip(b2, wvec(w, A2, c2))) for w in words(8))
        # also: w'c' equals wc restricted to the kept stages
        keep = [i for i in range(s) if i != m]
        ok_v = all([wvec(w, A, c)[i] for i in keep] == wvec(w, A2, c2) for w in words(8))
        results.append((trial, f"rank M = {rk} < {s-1}; deleted stage {m+1}; strictly lower: {ok_tri}; "
                               f"c'=A'1: {ok_c}; w'c' = wc on kept stages: {ok_v}; b'^T w'c' = b^T wc (|w|<=8): {ok_w}"))
    return results

# ---------------------------------------------------------------- polynomial helpers (numpy coefficient arrays, low->high)
from numpy.polynomial import polynomial as Pn

def img(w):
    """(w . t) for w = Z_1..Z_l: Z_l acts first; A -> integral from 0, C -> times t."""
    p = np.array([0.0, 1.0])
    for z in reversed(w):
        p = Pn.polyint(p) if z == "A" else Pn.polymulx(p)
    return p

def Jstar(om):
    """(J* om)(t) = int_t^1 om."""
    P = Pn.polyint(om)
    return Pn.polysub([Pn.polyval(1.0, P)], P)

def wstar(w, om):
    """w*(om) = Z_l* ... Z_1* om (Z_1* acts first)."""
    for z in w:
        om = Jstar(om) if z == "A" else Pn.polymulx(om)
    return om

def integ(f):
    P = Pn.polyint(f)
    return Pn.polyval(1.0, P) - Pn.polyval(0.0, P)

def rank(M, tol=1e-8):
    if M.size == 0:
        return 0
    sv = np.linalg.svd(M, compute_uv=False)
    return int(np.sum(sv > tol * max(1.0, sv[0])))

def null(M, tol=1e-8):
    if M.shape[0] == 0:
        return np.eye(M.shape[1])
    U, sv, Vt = np.linalg.svd(M)
    r = int(np.sum(sv > tol * max(1.0, sv[0])))
    return Vt[r:].T

# ---------------------------------------------------------------- Lemma Rank objects, numerical
def rank_objects(A, b, c, om, p, k, j, tol=1e-8):
    s = len(c)
    Lk = list(words(k))
    U = np.array([np.linalg.multi_dot([b] + [A if z == "A" else np.diag(c) for z in w] + [np.eye(s)])
                  if w else b.copy() for w in Lk]).T                                  # s x |L_k|, columns u_w
    deg = len(om) + k + 2
    Rm = np.zeros((deg, len(Lk)))
    for a, w in enumerate(Lk):
        ws = wstar(w, om); Rm[:len(ws), a] = ws
    dimR = rank(Rm, tol)
    N = null(Rm, tol)                                    # ker rho
    D = U[1:] @ N                                        # P u_x, x in ker rho
    dimD = rank(D, tol) if D.size else 0
    top = U[s - j:] if j > 0 else np.zeros((0, len(Lk)))
    K = null(top, tol)
    dimK = K.shape[1]
    dim_rhoK = rank(Rm @ K, tol) if dimK else 0
    KN = null(np.vstack([top, Rm]), tol)
    resid = np.max(np.abs(U[1:] @ KN)) if KN.size else 0.0
    return dict(dimR=dimR, dimD=dimD, dimK=dimK, dim_rhoK=dim_rhoK, dimKN=KN.shape[1],
                PuKN=resid, bound=j + dim_rhoK - dimR, U=U, Rm=Rm, K=K, Lk=Lk)

def adjoint_identity_err(A, b, c, om, p, k):
    s = len(c); err = 0.0
    for w in words(k):
        uw = b.copy()
        for z in w:
            uw = uw @ (A if z == "A" else np.diag(c))
        ws = wstar(w, om)
        for v in words(p - 2 - k):
            lhs = uw @ np.array(wvec(v, A, c))
            rhs = integ(Pn.polymul(ws, img(v)))
            err = max(err, abs(lhs - rhs) / max(1.0, abs(rhs)))
    return err

def irreducible_rank(A, c):
    s = len(c)
    V = np.array([wvec(w, A, c)[1:] for w in words(s - 2)])
    return rank(V, 1e-9), s - 1

def part3(folder):
    import re
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "sp912"))
    files = sorted(glob.glob(os.path.join(folder, "sol_p*_s*_n*_*.npy")))
    groups = {}
    for f in files:
        p, s, n, cs = re.search(r"sol_p(\d+)_s(\d+)_n(\d+)_cs([^_]+)_k", f).groups()
        groups.setdefault((int(p), int(s), int(n), cs), []).append(f)
    out = []
    for (p, s, n, cs), fl in sorted(groups.items()):
        fl = fl[:12]
        om = np.zeros(n + 1)
        for i in range(n + 1):
            om[i] = math.comb(n, i) * (-1) ** i / math.factorial(n)   # (1-t)^n / n!
        stats = dict(npts=0, reducible=0, adj=0.0, viol=[], PuKN=0.0, dims={}, Pdelta=[])
        for f in fl:
            x = np.load(f)
            A, b, c = unpack(x, s)
            stats["npts"] += 1
            rk, full = irreducible_rank(A, c)
            if rk < full:
                stats["reducible"] += 1
            for k in range(0, 4):
                if p - 2 - k < 0:
                    continue
                stats["adj"] = max(stats["adj"], adjoint_identity_err(A, b, c, om, p, k))
                for j in range(0, s - 1):
                    if p - k < s - j:
                        continue
                    o = rank_objects(A, b, c, om, p, k, j)
                    key = (k, j)
                    stats["dims"].setdefault(key, set()).add((o["dimR"], o["dimD"], o["dim_rhoK"], o["bound"]))
                    stats["PuKN"] = max(stats["PuKN"], o["PuKN"])
                    if rk == full and o["dimD"] > o["bound"]:
                        stats["viol"].append((os.path.basename(f), key, o["dimD"], o["bound"]))
            delta = A.T @ b - (1 - c) * b / (n + 1)
            stats["Pdelta"].append(np.max(np.abs(delta[1:])))
        out.append(((p, s, n, cs), stats))
    return out

def unpack(x, s):
    """layout of analysis/sp912/spinejit.py: c_2..c_s, a_ij (2<=j<i, row by row), b_2..b_s; a_i1, b_1 derived."""
    c = np.zeros(s); A = np.zeros((s, s)); b = np.zeros(s)
    c[1:] = x[:s - 1]; pos = s - 1
    for i in range(2, s):
        A[i, 1:i] = x[pos:pos + i - 1]; pos += i - 1
    b[1:] = x[pos:pos + s - 1]
    A[:, 0] = c - A.sum(1)
    b[0] = 1.0 - b.sum()
    return A, b, c

# ---------------------------------------------------------------- Part 2: the (6,6) witness, exact
def part2():
    import sympy as sp
    t = sp.symbols("t")
    Q = sp.Rational
    A = sp.zeros(6, 6)
    A[1, 0] = 1
    A[2, :2] = sp.Matrix([[Q(5, 8), Q(-1, 8)]])
    A[3, :3] = sp.Matrix([[Q(38, 81), Q(-7, 81), Q(-4, 81)]])
    A[4, :4] = sp.Matrix([[Q(5 * v, 194481) for v in (14285, -2428, -1408, -1188)]])
    A[5, :5] = sp.Matrix([[Q(63 * v, 110) for v in (6776, -1375, -2080, 5940, -9261)]])
    b = sp.Matrix([0, Q(1, 7168), Q(-1, 154), Q(27, 896), Q(-9261, 281600), Q(1, 3386880)])
    c = A * sp.ones(6, 1)
    C = sp.diag(*c)
    r = t**3 - Q(15, 8) * t**2 + Q(15, 14) * t - Q(5, 28)
    Js = lambda f: sp.integrate(f, (t, t, 1))
    Ji = lambda f: sp.integrate(f, (t, 0, t))
    def vv(w):
        v = c
        for z in reversed(w):
            v = A * v if z == "A" else C * v
        return v
    def im(w):
        f = t
        for z in reversed(w):
            f = Ji(f) if z == "A" else t * f
        return sp.expand(f)
    def ws(w, om):
        for z in w:
            om = Js(om) if z == "A" else t * om
        return sp.expand(om)
    out = []
    # irreducibility
    V = sp.Matrix([list(vv(w)[1:]) for w in words(4)])
    out.append(f"witness (6,6): rank of P(wc), |w|<=4: {V.rank()} (irreducible iff 5)")
    # adjoint identity, k = 1, |v| <= 3
    bad = 0
    for w in words(1):
        uw = b.T
        for z in w:
            uw = uw * (A if z == "A" else C)
        for v in words(3):
            if (uw * vv(v))[0] != sp.integrate(ws(w, r) * im(v), (t, 0, 1)):
                bad += 1
    out.append(f"adjoint identity u_w^T v c = int w*(r)(v.t), |w|<=1, |v|<=3: {bad} failures")
    # Lemma Rank, k = 1, j = 1 (p-k = 5 >= s-j = 5)
    L1 = list(words(1))
    U = sp.Matrix.hstack(*[(b.T * (sp.eye(6) if not w else (A if w[0] == "A" else C))).T for w in L1])
    Rpolys = [ws(w, r) for w in L1]
    Rm = sp.Matrix([[sp.Poly(f, t).coeff_monomial(t**d) for f in Rpolys] for d in range(5)])
    K = U[5:, :].nullspace()
    mom = lambda f: [sp.integrate(f * t**i, (t, 0, 1)) for i in range(1, 5)]
    out.append(f"k=1, j=1: dim R = {Rm.rank()}, dim ker rho = {3 - Rm.rank()}, dim K = {len(K)}")
    for x in K:
        rx = sp.expand(sum(x[a] * Rpolys[a] for a in range(3)))
        ux = U * x
        # Lemma 0: block 1..5 with weights ux[:5] satisfies G(rx;5,5)
        okb = all((ux[:5, :].T * vv(v)[:5, :])[0] == sp.integrate(rx * im(v), (t, 0, 1)) for v in words(3))
        out.append(f"  x = {list(x)}: u_x = {list(ux)}; r_x moments (m1..m4) = {mom(rx)}; block in G(r_x;5,5): {okb}")
    if len(K) == 2:
        M2 = sp.Matrix([mom(sp.expand(sum(x[a] * Rpolys[a] for a in range(3)))) for x in K])
        out.append(f"  moment images of rho(K) span (rows): {M2.tolist()}; rank {M2.rank()}")
    return out

if __name__ == "__main__":
    print("=== Part 1: Lemma Red deletion (exact)")
    for r in part1():
        print(" ", r)
    print("=== Part 2: (6,6) witness (exact)")
    for r in part2():
        print(" ", r)
    if len(sys.argv) > 1:
        print("=== Part 3: numerical spine points")
        for key, st in part3(sys.argv[1]):
            print(f"{key}: points {st['npts']}, reducible {st['reducible']}, adjoint-identity rel. err {st['adj']:.1e}, "
                  f"max |P u_x| on K∩ker(rho) {st['PuKN']:.1e}, violations {st['viol'][:3]}, "
                  f"max|P delta| min/max {min(st['Pdelta']):.1e}/{max(st['Pdelta']):.1e}")
            for kj, v in sorted(st["dims"].items()):
                print(f"    (k,j)={kj}: (dimR, dimD, dim rho(K), bound j+dim rho(K)-dimR) in {sorted(v)}")
