"""The eight opening tests of README Sec. 6 at one A end, modulo a prime p (own implementation).

Polynomials in the node variables (c, Y, X) are dicts {(i, j, l): coeff mod p}; a generator carries
a prescribed multidegree (dc, dY, dX), and is read as bihomogeneous in (c0:c1), (Y0:Y1), (X0:X1).
A Macaulay matrix of full column rank at multidegree D means every monomial of multidegree D lies in
the ideal, so there is no common zero in P^1 x P^1 x P^1 (in the variables present).
"""
import itertools as it
import random
import flint

STATES = ('Ia', 'Ib', 'IIa', 'IIb')


# ---------- polynomials in (c,Y,X) mod p ----------
def padd(a, b_, p):
    r = dict(a)
    for kk, v in b_.items():
        r[kk] = (r.get(kk, 0) + v) % p
    return {kk: v for kk, v in r.items() if v}


def pscale(a, s, p):
    return {kk: v * s % p for kk, v in a.items() if v * s % p}


def pmul(a, b_, p):
    r = {}
    for k1, v1 in a.items():
        for k2, v2 in b_.items():
            kk = (k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2])
            r[kk] = (r.get(kk, 0) + v1 * v2) % p
    return {kk: v for kk, v in r.items() if v}


def const(v, p):
    v %= p
    return {(0, 0, 0): v} if v else {}


C_ = {(1, 0, 0): 1}
Y_ = {(0, 1, 0): 1}
X_ = {(0, 0, 1): 1}


# ---------- polynomials in t with node-polynomial coefficients: list index = t-degree ----------
def tpoly_mul(P, Q, p):
    r = [dict() for _ in range(len(P) + len(Q) - 1)]
    for i, a in enumerate(P):
        for j, b_ in enumerate(Q):
            if a and b_:
                r[i + j] = padd(r[i + j], pmul(a, b_, p), p)
    return r


def tpoly_t(P):
    return [dict()] + [dict(a) for a in P]


def tpoly_J(P, p):
    return [dict()] + [pscale(a, pow(j + 1, -1, p), p) for j, a in enumerate(P)]


def lin(root, p):
    """t - root, root a node polynomial."""
    return [pscale(root, p - 1, p), const(1, p)]


def opening(state, p):
    """Return (h, deg_h, q, deg_q, vars_present)."""
    half = pow(2, -1, p)
    if state in ('Ia', 'Ib'):
        q = [dict(), dict(), const(1, p)]                     # t^2
        q = tpoly_mul(q, lin(C_, p), p)
        q = tpoly_mul(q, lin(C_, p), p)
        dq = (2, 0, 0)
    else:
        q = [dict(), const(1, p)]                              # t
        q = tpoly_mul(q, lin(C_, p), p)
        q = tpoly_mul(q, lin(pscale(C_, half, p), p), p)
        q = tpoly_mul(q, lin(Y_, p), p)
        dq = (2, 1, 0)
    if state in ('Ia', 'IIa'):
        h = tpoly_J(q, p)
        dh = dq
    else:
        h = tpoly_mul(q, lin(X_, p), p)
        dh = (dq[0], dq[1], 1)
    return h, dh, q, dq


# ---------- quotient projection ----------
def solve_mod(M, rhs, p):
    """Solve M x = rhs (square, invertible) mod p; M as list of lists."""
    n = len(M)
    A = [list(M[i]) + [rhs[i]] for i in range(n)]
    for col in range(n):
        piv = next(r for r in range(col, n) if A[r][col] % p)
        A[col], A[piv] = A[piv], A[col]
        inv = pow(A[col][col], -1, p)
        A[col] = [x * inv % p for x in A[col]]
        for r in range(n):
            if r != col and A[r][col]:
                fac = A[r][col]
                A[r] = [(x - fac * y_) % p for x, y_ in zip(A[r], A[col])]
    return [A[i][n] for i in range(n)]


def det3(M, p):
    return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
            - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])) % p


def projector(v, p):
    """v: coefficient list (index t-degree, v[0] = 0) of the end's quintic.
    Returns a function mapping a t-polynomial (node-poly coefficients, degrees 1..6) to 3 node polys,
    the coordinates of its class in V_6 / <v, tv, Jv>, with a unit pivot minor."""
    v = [x % p for x in v] + [0] * (8 - len(v))
    tv = [0] + v[:7]
    Jv = [0] + [v[j] * pow(j + 1, -1, p) % p for j in range(7)]
    basis = [v[1:7], tv[1:7], Jv[1:7]]                  # coordinates t^1..t^6
    for P in it.combinations(range(6), 3):
        Mp = [[basis[bb][i] for bb in range(3)] for i in P]   # rows = coords, cols = basis vectors
        if det3(Mp, p):
            break
    else:
        raise ValueError('v, tv, Jv dependent mod p')
    R = [i for i in range(6) if i not in P]
    # pi(w) = w_R - B_R * Mp^{-1} w_P ; precompute coefficients: pi(w)_r = w_r - sum_i coef[r][i] w_P[i]
    # columns of Mp^{-1}: solve Mp x = e_i
    inv_cols = [solve_mod(Mp, [1 if s == i else 0 for s in range(3)], p) for i in range(3)]
    coef = []
    for r in R:
        Br = [basis[bb][r] for bb in range(3)]
        # row of B_R Mp^{-1}: sum_bb Br[bb] * (Mp^{-1})[bb][i]
        coef.append([sum(Br[bb] * inv_cols[i][bb] for bb in range(3)) % p for i in range(3)])

    def pi(w):
        w = list(w) + [dict()] * (8 - len(w))
        coords = w[1:7]
        out = []
        for ri, r in enumerate(R):
            acc = dict(coords[r])
            for i, Pi in enumerate(P):
                if coeffs := coef[ri][i]:
                    acc = padd(acc, pscale(coords[Pi], (p - coeffs) % p, p), p)
            out.append(acc)
        return out
    return pi, P


def fact_table(n):
    f = [1]
    for i in range(1, n + 1):
        f.append(f[-1] * i)
    return f


FT = fact_table(40)


def pairing(P, w, p):
    """B(P, w) with P a t-poly of node polys and w a coefficient list mod p."""
    acc = {}
    for i, a in enumerate(P):
        if not a:
            continue
        for j, wj in enumerate(w):
            if wj % p == 0:
                continue
            cst = FT[i] * FT[j] * pow(FT[i + j + 1], -1, p) * wj % p
            acc = padd(acc, pscale(a, cst, p), p)
    return acc


def stage7_quot(v, p):
    """(c^5 v(Y) - Y^3(6Y^2-15Yc+10c^2) v(c)) / (c Y (Y-c)) as node poly, multidegree (5,3,0).
    Exact quotient computed termwise over Z (precomputed by sympy in STAGE7)."""
    acc = {}
    for i in range(1, 6):
        if v[i] % p:
            for kk, val in STAGE7[i].items():
                acc = padd(acc, {kk: val * v[i] % p}, p)
    return acc


def _stage7_table():
    import sympy as S
    c, Y = S.symbols('c Y')
    tab = {}
    for i in range(1, 6):
        num = S.expand(c**5 * Y**i - Y**3 * (6 * Y**2 - 15 * Y * c + 10 * c**2) * c**i)
        q, r = S.div(S.Poly(num, c, Y), S.Poly(S.expand(c * Y * (Y - c)), c, Y))
        assert r.is_zero
        tab[i] = {(e[0], e[1], 0): int(v) for e, v in q.terms()}
        for e in q.monoms():
            assert e[0] <= 5 and e[1] <= 3
    return tab


STAGE7 = _stage7_table()


def minors3(vecs, p):
    out = []
    for tri in it.combinations(range(len(vecs)), 3):
        A = [vecs[s] for s in tri]          # each vec: 3 node polys
        m = {}
        for perm, sgn in (((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1),
                          ((0, 2, 1), -1), ((2, 1, 0), -1), ((1, 0, 2), -1)):
            term = pmul(pmul(A[0][perm[0]], A[1][perm[1]], p), A[2][perm[2]], p)
            m = padd(m, pscale(term, sgn % p, p), p)
        out.append((m, tri))
    return out


def addd(*ds):
    return tuple(sum(x) for x in zip(*ds))


def generators(state, flag, v, w, p):
    """List of (node poly, prescribed multidegree) for one test.  v: end quintic coefficients;
    w: coefficients of the polynomial paired with J^2 h in F2 (J of the opposite quintic)."""
    h, dh, q, dq = opening(state, p)
    pi, _ = projector(v, p)
    th = tpoly_t(h)
    Jh = tpoly_J(h, p)
    vecs = [pi(h), pi(th), pi(Jh)]
    degs = [dh, dh, dh]
    if state in ('Ib', 'IIb'):
        J2q = tpoly_J(tpoly_J(q, p), p)
        vecs.append(pi(J2q))
        degs.append(dq)
    gens = []
    for m, tri in minors3(vecs, p):
        gens.append((m, addd(*[degs[s] for s in tri])))
    if flag == 'F4':
        for e in pi(Jh):
            gens.append((e, dh))
    else:
        a, b_ = vecs[0], vecs[1]
        for i, j in ((0, 1), (0, 2), (1, 2)):
            m = padd(pmul(a[i], b_[j], p), pscale(pmul(a[j], b_[i], p), p - 1, p), p)
            gens.append((m, addd(dh, dh)))
        J2h = tpoly_J(tpoly_J(h, p), p)
        gens.append((pairing(J2h, w, p), dh))
    if state in ('IIa', 'IIb'):
        gens.append((stage7_quot(v, p), (5, 3, 0)))
    for g, d in gens:
        for e in g:
            assert all(e[i] <= d[i] for i in range(3)), (state, flag, e, d)
    return gens


def present(state):
    return {'Ia': (1, 0, 0), 'Ib': (1, 0, 1), 'IIa': (1, 1, 0), 'IIb': (1, 1, 1)}[state]


def macaulay_full_rank(gens, D, mask, p):
    """True if the Macaulay matrix of gens at multidegree D has full column rank mod p."""
    rng = [range(D[i] + 1) if mask[i] else range(1) for i in range(3)]
    cols = list(it.product(*rng))
    cidx = {cc: n for n, cc in enumerate(cols)}
    rows = []
    for g, d in gens:
        if not g:
            continue                      # a zero generator adds no row
        if any(d[i] > D[i] for i in range(3) if mask[i]):
            continue
        srng = [range(D[i] - d[i] + 1) if mask[i] else range(1) for i in range(3)]
        for sh in it.product(*srng):
            row = [0] * len(cols)
            for e, val in g.items():
                row[cidx[(e[0] + sh[0], e[1] + sh[1], e[2] + sh[2])]] = val
            rows.append(row)
    if len(rows) < len(cols):
        return False, 0, len(cols)
    M = flint.nmod_mat(rows, p)
    r = M.rank()
    return r == len(cols), r, len(cols)


DEGREE_LADDER = {
    'Ia': [(d, 0, 0) for d in range(6, 13)],
    'Ib': [(d, 0, e) for d in range(6, 11) for e in range(2, 7)],
    'IIa': [(d, e, 0) for d in range(6, 11) for e in range(3, 7)],
    'IIb': [(d, e, f) for d in range(6, 10) for e in range(3, 6) for f in range(2, 6)],
}


def run_test(state, flag, v, w, p, planted=False, seed=1, Dfixed=None):
    gens = generators(state, flag, v, w, p)
    mask = present(state)
    if planted:
        rnd = random.Random(seed)
        pt = [rnd.randrange(1, p) if mask[i] else 0 for i in range(3)]
        new = []
        for g, d in gens:
            val = sum(cf * pow(pt[0], e[0], p) * pow(pt[1], e[1], p) * pow(pt[2], e[2], p)
                      for e, cf in g.items()) % p
            new.append((padd(g, const(-val, p), p), d))
        gens = new
    ladder = [Dfixed] if Dfixed else sorted(DEGREE_LADDER[state], key=lambda D: (D[0]+1)*(D[1]+1)*(D[2]+1))
    for D in ladder:
        if any(d[i] > D[i] for g, d in gens for i in range(3) if mask[i]):
            continue
        ok, r, ncol = macaulay_full_rank(gens, D, mask, p)
        if ok:
            return True, D, r
    return False, None, None


def all_eight(v, w, p, planted=False):
    res = {}
    for s in STATES:
        for fl in ('F2', 'F4'):
            res[(s, fl)] = run_test(s, fl, v, w, p, planted=planted)
    return res
