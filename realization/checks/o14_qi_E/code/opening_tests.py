"""Q24 (third implementation): the eight opening tests at the opposite (non-endpoint) end of branch 1,
at degree-one places of the seven Galois orbits of roots of e.  Own code, pure Python, arithmetic mod p.

Specification followed (README = cgpt/order14-24/README.md):
  * Sec. 8: endpoint quintic F in units of the central node k, m = 1:
        F_1 = 1, F_{i+1} = (i-5)(i+8-b) / ((i+1)(i+1-m)) F_i;  physical f_i = k^(5-i) F_i.
    Middle rows: B(t^a J^d f, t^j), j = 1..5, (a,d) in (0,1),(1,1),(0,2),(2,1),(1,2),(0,3)
    (Jg annihilates Q_2(f) = <f,tf,t^2f,Jf,tJf,J^2f>, moved across B; Sec. 8 last paragraph and Sec. 7).
  * Sec. 6 "Excluding the ten orbits by the openings": S_v = <v,tv,Jv>, pi: V_6 -> V_6/S_v,
    q = t^2(t-c)^2 (I) or t(t-c)(t-c/2)(t-Y) (II); h = Jq (alpha) or (t-X)q (beta);
    rank minors of [pi h, pi th, pi Jh (, pi J^2q in beta)] (span <= 2);
    F4: pi(Jh) = 0;  F2: pi h, pi th dependent, plus the pairing row, which for branch 1 is
    B(J^2 h, J F_phys) = 0 (Sec. 8 "Checking the finite orbits");
    II: (c^5 v(Y) - Y^3(6Y^2-15Yc+10c^2) v(c)) / (cY(Y-c)) = 0.
    Prescribed multidegrees in (c, Y, X): coefficients of h -> (2,1,1), of q -> (2,1,0), sums for minors,
    deg h for the pairing, (5,3,0) for the stage-seven equation.
  * B(t^i, t^j) = i! j! / (i+j+1)!,  J t^n = t^(n+1)/(n+1).

A test is "excluded" at a place when the Macaulay matrix of its homogenized generators at some multidegree
has full column rank modulo p (lifting argument: README Sec. 6, re-derived in o14_branch1_b Sec. 4).
"""
import random
import sys

# ---------------------------------------------------------------- modular helpers
def inv(a, p):
    a %= p
    if a == 0:
        raise ZeroDivisionError("not invertible mod p")
    return pow(a, p - 2, p)

def fact(n):
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r

def Bmono(n, j, p):
    """B(t^n, t^j) = n! j! / (n+j+1)! mod p (needs p > n+j+1)."""
    assert n + j + 1 < p
    return fact(n) * fact(j) % p * inv(fact(n + j + 1), p) % p

def rank_mod(rows, p):
    """Rank of a list of rows (lists of ints) mod p, by Gaussian elimination."""
    M = [[x % p for x in r] for r in rows]
    if not M:
        return 0
    ncol = len(M[0])
    r = 0
    for col in range(ncol):
        piv = None
        for i in range(r, len(M)):
            if M[i][col]:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        iv = inv(M[r][col], p)
        M[r] = [x * iv % p for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][col]:
                f = M[i][col]
                M[i] = [(x - f * y) % p for x, y in zip(M[i], M[r])]
        r += 1
        if r == len(M):
            break
    return r

def kernel_mod(rows, ncol, p):
    """Basis of the right kernel of the matrix (rows) mod p."""
    M = [[x % p for x in r] for r in rows]
    pivcols = []
    r = 0
    for col in range(ncol):
        piv = None
        for i in range(r, len(M)):
            if M[i][col]:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        iv = inv(M[r][col], p)
        M[r] = [x * iv % p for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][col]:
                f = M[i][col]
                M[i] = [(x - f * y) % p for x, y in zip(M[i], M[r])]
        pivcols.append(col)
        r += 1
    free = [j for j in range(ncol) if j not in pivcols]
    basis = []
    for fcol in free:
        v = [0] * ncol
        v[fcol] = 1
        for i, pc in enumerate(pivcols):
            v[pc] = (-M[i][fcol]) % p
        basis.append(v)
    return basis

def det_mod(M, p):
    M = [[x % p for x in r] for r in M]
    n = len(M)
    d = 1
    for col in range(n):
        piv = next((i for i in range(col, n) if M[i][col]), None)
        if piv is None:
            return 0
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            d = -d
        d = d * M[col][col] % p
        iv = inv(M[col][col], p)
        for i in range(col + 1, n):
            if M[i][col]:
                f = M[i][col] * iv % p
                M[i] = [(x - f * y) % p for x, y in zip(M[i], M[col])]
    return d % p

# ---------------------------------------------------------------- polynomials in t with scalar coefficients
def tmul_s(f):                      # t * f
    return [0] + list(f)

def J_s(f, p):                      # integral from 0
    out = [0] * (len(f) + 1)
    for n, a in enumerate(f):
        out[n + 1] = a * inv(n + 1, p) % p
    return out

def pairing_s(u, w, p):             # B(u, w) for scalar polynomials
    s = 0
    for n, a in enumerate(u):
        if a:
            for m, bcoef in enumerate(w):
                if bcoef:
                    s += a * bcoef % p * Bmono(n, m, p)
    return s % p

def evalpoly_s(f, x, p):
    s = 0
    for a in reversed(f):
        s = (s * x + a) % p
    return s

# ---------------------------------------------------------------- multivariate polynomials in (c, Y, X) as dicts
def padd(a, b, p):
    out = dict(a)
    for k, v in b.items():
        out[k] = (out.get(k, 0) + v) % p
        if out[k] == 0:
            del out[k]
    return out

def pscale(a, s, p):
    s %= p
    if s == 0:
        return {}
    return {k: v * s % p for k, v in a.items()}

def pmul(a, b, p):
    out = {}
    for k1, v1 in a.items():
        for k2, v2 in b.items():
            k = (k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2])
            out[k] = (out.get(k, 0) + v1 * v2) % p
    return {k: v for k, v in out.items() if v}

def pconst(s, p):
    s %= p
    return {(0, 0, 0): s} if s else {}

VAR = {"c": (1, 0, 0), "Y": (0, 1, 0), "X": (0, 0, 1)}
def pvar(name):
    return {VAR[name]: 1}

# polynomials in t with dict coefficients
def tmul_P(f):
    return [{}] + list(f)

def J_P(f, p):
    out = [{}] * (len(f) + 1)
    out = [dict() for _ in range(len(f) + 1)]
    for n, a in enumerate(f):
        out[n + 1] = pscale(a, inv(n + 1, p), p)
    return out

def tpoly_mul_linear(f, root, p):
    """(t - root) * f, root a dict polynomial."""
    out = [dict() for _ in range(len(f) + 1)]
    for n, a in enumerate(f):
        out[n + 1] = padd(out[n + 1], a, p)
        out[n] = padd(out[n], pscale(pmul(a, root, p), -1, p), p)
    return out

def pairing_P_s(u, w, p):
    """B(u, w) with u having dict coefficients and w scalar."""
    out = {}
    for n, a in enumerate(u):
        if not a:
            continue
        s = 0
        for m, bcoef in enumerate(w):
            if bcoef:
                s += bcoef * Bmono(n, m, p)
        out = padd(out, pscale(a, s, p), p)
    return out

# ---------------------------------------------------------------- forms (homogenized), Macaulay matrices
def homog(a, deg):
    """Homogenize an affine dict polynomial to multidegree deg: checks the degree bound and returns (deg, dict).
    The dict keys are the exponents of c1, Y1, X1; c0, Y0, X0 carry the complements."""
    for k in a:
        assert all(k[i] <= deg[i] for i in range(3)), ("degree bound violated", k, deg)
    return (tuple(deg), dict(a))

def fmul(F, G, p):
    return (tuple(F[0][i] + G[0][i] for i in range(3)), pmul(F[1], G[1], p))

def fsub(F, G, p):
    assert F[0] == G[0]
    return (F[0], padd(F[1], pscale(G[1], -1, p), p))

def monomials(deg):
    return [(i, j, k) for i in range(deg[0] + 1) for j in range(deg[1] + 1) for k in range(deg[2] + 1)]

def macaulay_rank(gens, delta, p):
    cols = monomials(delta)
    idx = {m: n for n, m in enumerate(cols)}
    rows = []
    for (dg, poly) in gens:
        if not poly:
            continue
        if any(dg[i] > delta[i] for i in range(3)):
            continue
        for mu in monomials(tuple(delta[i] - dg[i] for i in range(3))):
            r = [0] * len(cols)
            for k, v in poly.items():
                r[idx[(k[0] + mu[0], k[1] + mu[1], k[2] + mu[2])]] = v
            rows.append(r)
    return rank_mod(rows, p), len(cols), len(rows)

def eval_form(F, pt, p):
    """Evaluate a form at a point of (P^1)^3 given as ((c0,c1),(Y0,Y1),(X0,X1))."""
    deg, poly = F
    s = 0
    for k, v in poly.items():
        term = v
        for i in range(3):
            x0, x1 = pt[i]
            term = term * pow(x1, k[i], p) % p * pow(x0, deg[i] - k[i], p) % p
        s += term
    return s % p

# ---------------------------------------------------------------- the data at a place
def endpoint_quintic(beta, kappa, p, m=1):
    F = {1: 1}
    for i in range(1, 5):
        F[i + 1] = F[i] * (i - 5) * (i + 8 - beta) % p * inv((i + 1) * (i + 1 - m), p) % p
    f = [0] * 6
    for i in range(1, 6):
        f[i] = pow(kappa, 5 - i, p) * F[i] % p
    return f

MIDDLE = [(0, 1), (1, 1), (0, 2), (2, 1), (1, 2), (0, 3)]

def middle_rows(f, p):
    rows = []
    for (a, d) in MIDDLE:
        u = list(f)
        for _ in range(d):
            u = J_s(u, p)
        for _ in range(a):
            u = tmul_s(u)
        rows.append([pairing_s(u, [0] * j + [1], p) for j in range(1, 6)])
    return rows

def partner(f, p):
    rows = middle_rows(f, p)
    rk = rank_mod(rows, p)
    ker = kernel_mod(rows, 5, p)
    if rk != 4 or len(ker) != 1:
        return rk, None
    g = [0] + ker[0]          # coefficients of t^0..t^5
    return rk, g

def projection(v, p):
    """pi: V_6 -> V_6/S_v.  Returns (pivots, list of linear functionals on coefficient vectors of t^1..t^6)."""
    cols = [list(v) + [0] * (7 - len(v)), tmul_s(v)[:7], J_s(v, p)[:7]]
    cols = [c + [0] * (7 - len(c)) for c in cols]
    for c in cols:
        assert c[0] == 0 and len(c) == 7
    rowsS = [[cols[j][r] for j in range(3)] for r in range(1, 7)]   # 6 x 3, row r-1 = coefficient of t^r
    from itertools import combinations
    piv = None
    for comb in combinations(range(6), 3):
        if det_mod([rowsS[r] for r in comb], p):
            piv = comb
            break
    if piv is None:
        return None, None
    funcs = []
    for r in range(6):
        if r in piv:
            continue
        # pi_r(w) = det [ S rows piv + r | w rows piv + r ], expanded along the last column
        rr = list(piv) + [r]
        lam = [0] * 6
        for pos, row in enumerate(rr):
            minor = [rowsS[x] for x in rr if x != row]
            sign = (-1) ** (pos + 3)
            lam[row] = sign * det_mod(minor, p) % p
        funcs.append(lam)
    return piv, funcs

def apply_pi(funcs, w, p):
    """w: t-polynomial with dict coefficients (degree <= 6, w[0] must be 0)."""
    w = list(w) + [dict() for _ in range(7 - len(w))]
    assert not w[0], "constant term in V_6 element"
    out = []
    for lam in funcs:
        acc = {}
        for r in range(6):
            if lam[r]:
                acc = padd(acc, pscale(w[r + 1], lam[r], p), p)
        out.append(acc)
    return out

def opening_poly(state, beta_flag, p):
    """Returns (q, h, deg_q, deg_h) with dict coefficients; state 'I' or 'II', beta_flag True for beta."""
    c = pvar("c")
    one = pconst(1, p)
    if state == "I":
        q = [{}, {}, pmul(c, c, p), pscale(c, -2, p), one]              # t^2 (t-c)^2
        dq = (2, 0, 0)
    else:
        q = [one]
        q = tpoly_mul_linear(q, {}, p)                                  # t
        q = tpoly_mul_linear(q, c, p)                                   # (t - c)
        q = tpoly_mul_linear(q, pscale(c, inv(2, p), p), p)             # (t - c/2)
        q = tpoly_mul_linear(q, pvar("Y"), p)                           # (t - Y)
        dq = (2, 1, 0)
    if beta_flag:
        h = tpoly_mul_linear(q, pvar("X"), p)
        dh = (dq[0], dq[1], 1)
    else:
        h = J_P(q, p)
        dh = dq
    return q, h, dq, dh

def minors3(vecs):
    from itertools import combinations
    return list(combinations(range(len(vecs)), 3))

def det3_forms(F, p):
    """F: 3x3 list of forms (rows = coordinates, columns = vectors)."""
    out = None
    for perm, sgn in [((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((0, 2, 1), -1), ((2, 1, 0), -1), ((1, 0, 2), -1)]:
        t = fmul(fmul(F[0][perm[0]], F[1][perm[1]], p), F[2][perm[2]], p)
        if sgn < 0:
            t = (t[0], pscale(t[1], -1, p))
        out = t if out is None else (out[0], padd(out[1], t[1], p))
    return out

def stage_seven(v, p):
    """(c^5 v(Y) - Y^3 (6Y^2 - 15Yc + 10c^2) v(c)) / (c Y (Y - c)) as a dict polynomial, exact division checked."""
    num2 = {}
    for n, a in enumerate(v):
        if a:
            num2 = padd(num2, {(5, n, 0): a}, p)
    sec = {}
    for n, a in enumerate(v):
        if a:
            for (ec, eY, s) in [(n, 5, 6), (n + 1, 4, -15), (n + 2, 3, 10)]:
                sec = padd(sec, {(ec, eY, 0): a * s % p}, p)
    num = padd(num2, pscale(sec, -1, p), p)
    # divide by c and by Y
    for k in num:
        assert k[0] >= 1 and k[1] >= 1, "numerator not divisible by cY"
    num = {(k[0] - 1, k[1] - 1, 0): v_ for k, v_ in num.items()}
    # divide by (Y - c): treat as polynomial in Y with coefficients in F_p[c]
    quo = {}
    rem = dict(num)
    while rem:
        dY = max(k[1] for k in rem)
        if dY == 0:
            break
        lead = {k: v_ for k, v_ in rem.items() if k[1] == dY}
        # lead / Y -> term of quotient
        qterm = {(k[0], k[1] - 1, 0): v_ for k, v_ in lead.items()}
        quo = padd(quo, qterm, p)
        rem = padd(rem, pscale(pmul(qterm, {(0, 1, 0): 1, (1, 0, 0): p - 1}, p), -1, p), p)
    assert not rem, "stage-seven numerator not divisible by (Y - c)"
    return quo

def test_generators(v, fphys, state, beta_flag, F_variant, p, include_pair=True):
    """Homogenized generators of one opening test at an end with quintic v."""
    piv, funcs = projection(v, p)
    if funcs is None:
        raise RuntimeError("v, tv, Jv dependent mod p")
    q, h, dq, dh = opening_poly(state, beta_flag, p)
    th = tmul_P(h)
    Jh = J_P(h, p)
    vecs = [apply_pi(funcs, h, p), apply_pi(funcs, th, p), apply_pi(funcs, Jh, p)]
    degs = [dh, dh, dh]
    if beta_flag:
        J2q = J_P(J_P(q, p), p)
        vecs.append(apply_pi(funcs, J2q, p))
        degs.append(dq)
    hv = [[homog(vecs[j][i], degs[j]) for j in range(len(vecs))] for i in range(3)]   # rows = coordinates
    gens = []
    for comb in minors3(vecs):
        F = [[hv[i][j] for j in comb] for i in range(3)]
        gens.append(("rank" + str(comb), det3_forms(F, p)))
    if F_variant == "F4":
        for i in range(3):
            gens.append(("F4_" + str(i), hv[i][2]))
    else:
        for (i1, i2) in [(0, 1), (0, 2), (1, 2)]:
            m = fsub(fmul(hv[i1][0], hv[i2][1], p), fmul(hv[i2][0], hv[i1][1], p), p)
            gens.append(("F2_minor" + str((i1, i2)), m))
        if include_pair:
            J2h = J_P(J_P(h, p), p)
            JF = J_s(fphys, p)
            gens.append(("F2_pair", homog(pairing_P_s(J2h, JF, p), dh)))
    if state == "II":
        gens.append(("stage7", homog(stage_seven(v, p), (5, 3, 0))))
    return gens

def search_delta(gens, p, extra=6):
    base = [max(g[1][0][i] for g in gens if g[1][1]) for i in range(3)]
    present = [i for i in range(3) if base[i] > 0]
    cands = []
    from itertools import product
    ranges = [range(base[i], base[i] + extra + 1) if i in present else range(0, 1) for i in range(3)]
    for d in product(*ranges):
        ncols = (d[0] + 1) * (d[1] + 1) * (d[2] + 1)
        cands.append((ncols, d))
    cands.sort()
    for ncols, d in cands:
        rk, nc, nr = macaulay_rank([g[1] for g in gens], d, p)
        if rk == nc:
            return d, nc, nr
    return None, None, None

def planted(gens, p, rng):
    """Shift every generator by a multiple of one monomial so that a random point of (P^1)^3 is a common zero."""
    pt = tuple((rng.randrange(1, p), rng.randrange(1, p)) for _ in range(3))
    out = []
    for name, F in gens:
        deg, poly = F
        if not poly:
            out.append((name, F))
            continue
        val = eval_form(F, pt, p)
        mono = (deg, {(0, 0, 0): 1})            # c0^.. Y0^.. X0^.. (nonzero at pt)
        mv = eval_form(mono, pt, p)
        G = (deg, padd(poly, pscale({(0, 0, 0): 1}, -val * inv(mv, p), p), p))
        assert eval_form(G, pt, p) == 0
        out.append((name, G))
    return out, pt

STATES = [(s, bflag, Fv) for s in ("I", "II") for bflag in (False, True) for Fv in ("F2", "F4")]
def state_name(s, bflag, Fv):
    return "%s-%s %s" % (s, "beta" if bflag else "alpha", Fv)
