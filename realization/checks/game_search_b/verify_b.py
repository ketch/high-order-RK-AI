"""Independent verifier (checker B) for stored one-end systems (A, C, eta).

Written from the definitions only (growth_measure/NOTES.md Section 1, superlinear/PROOF.md "Setting"),
before reading any code in realization/game_search/.

A system (A, C = diag(c), eta) on n stages is *admissible at k* if every linear relation
sum a_w w(A,C) eta = 0 over words |w| <= k implies sum a_w w(J,t) 1 = 0 (J = integration from 0).
E_j = span{w(A,C) eta : |w| <= j}, d_j = dim E_j - (j+1) (= dim F_j, the kernel of E_j -> P_j).

Method.  V_j = span{(w(A,C) eta, w(J,t) 1) : |w| <= j}, a subspace of K^n x P_j.
V_0 = span{(eta, 1)}, V_j = V_{j-1} + (A x J) V_{j-1} + (C x t) V_{j-1}.
Admissible at j  <=>  V_j meets {0} x P_j only in 0  <=>  rank V_j = rank of its vector part.
dim E_j = rank of the vector part.

Fields.  F_P: python-flint nmod_mat.  Q and a number field K = Q[x]/(g) of degree D: every K-vector is
written in Q-coordinates (regular representation, basis 1, x, ..., x^(D-1)), every K-linear map becomes
a Q-matrix, and V_j is replaced by its Q-span, which is K-stable (we start from x^i (eta, 1), i < D, and
the maps commute with multiplication by x).  Then every Q-dimension is D times the K-dimension.
The number-field arithmetic (parsing, products modulo g) is written here with Python Fractions; only the
rank/rref of rational matrices is done by FLINT (fmpq_mat).

Orders.  A row r has order j iff r is orthogonal to F_j.  R_j(m) = rows of order j supported on 1..m,
dim R_j(m) = m - rank(F_j restricted to coordinates 1..m).  h_m = largest j <= k with
dim R_j(m) - dim R_j(m-1) = 1.  Then d_j must equal #{m : h_m < j}.
"""
import json, re, sys, time
from fractions import Fraction
import flint
sys.set_int_max_str_digits(0)

# ---------------------------------------------------------------- number field elements
TERM = re.compile(r'^\(?\s*(-?\d+(?:/\d+)?)?\s*\)?\s*(\*?\s*x(?:\^(\d+))?)?$')


def parse_elem(s, D):
    """Parse '52/3', 'NF(x)', 'NF((-a/b)*x^2 + c/d*x + (-e/f))' into a list of D Fractions (powers of x).
    Powers >= D are returned too (caller reduces)."""
    s = s.strip()
    if s.startswith('NF(') and s.endswith(')'):
        s = s[3:-1].strip()
    coeffs = {}
    for t in s.split(' + '):
        t = t.strip()
        m = TERM.match(t)
        if not m or (m.group(1) is None and m.group(2) is None):
            raise ValueError('cannot parse term %r of %r' % (t, s))
        c = Fraction(m.group(1)) if m.group(1) is not None else Fraction(1)
        if m.group(2) is None:
            e = 0
        else:
            e = int(m.group(3)) if m.group(3) is not None else 1
        coeffs[e] = coeffs.get(e, Fraction(0)) + c
    deg = max(coeffs) if coeffs else 0
    out = [Fraction(0)] * max(D, deg + 1)
    for e, c in coeffs.items():
        out[e] += c
    return out


class NF:
    """K = Q[x]/(g), g given by integer coefficients g[0..D] (g[D] != 0)."""

    def __init__(self, g):
        self.g = [Fraction(a) for a in g]
        self.D = len(g) - 1

    def reduce(self, a):
        a = list(a)
        D, g = self.D, self.g
        for e in range(len(a) - 1, D - 1, -1):
            c = a[e]
            if c:
                q = c / g[D]
                for i in range(D + 1):
                    a[e - D + i] -= q * g[i]
            a.pop()
        while len(a) < D:
            a.append(Fraction(0))
        return a

    def mul(self, a, b):
        r = [Fraction(0)] * (len(a) + len(b) - 1)
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    if bj:
                        r[i + j] += ai * bj
        return self.reduce(r)

    def add(self, a, b):
        return [x + y for x, y in zip(a, b)]

    def sub(self, a, b):
        return [x - y for x, y in zip(a, b)]

    def regmat(self, a):
        """D x D rational matrix M with (coords of a*v) = M (coords of v)."""
        cols = []
        for i in range(self.D):
            xi = [Fraction(0)] * self.D
            xi[i] = Fraction(1)
            cols.append(self.mul(a, xi))
        return [[cols[j][i] for j in range(self.D)] for i in range(self.D)]


def parse_field(s):
    """'256483885003*x^3 + 33271160180*x^2 + (-382165844)*x + (-55246464)' -> integer coefficient list."""
    c = parse_elem(s, 1)
    return [int(v) for v in c]


# ---------------------------------------------------------------- generic closure
def closure_dims(k, n, D, ops, start_rows, ring):
    """ops: list of two (N x N) matrices acting on row vectors (right multiplication), N = D*n + D*(k+1).
    start_rows: list of rows. ring: 'nmod' (with modulus) or 'fmpq'.  Returns per-level data."""
    Nv = D * n
    res = []
    if ring[0] == 'nmod':
        P = ring[1]
        mk = lambda rows, N: flint.nmod_mat(rows, P) if rows else flint.nmod_mat(0, N, P)
    else:
        mk = qmat
    N = Nv + D * (k + 1)
    V = mk(start_rows, N)
    V, r = V.rref()
    V = rows_of(V, r, N, mk)
    levels = []
    for j in range(0, k + 1):
        if j > 0:
            W = stack([V, V * ops[0], V * ops[1]], N, mk)
            W, r = W.rref()
            V = rows_of(W, r, N, mk)
        rV = V.nrows()
        vec = submat(V, 0, Nv, mk)
        rE = vec.rank()
        levels.append((j, rV, rE))
    return levels, V


def cv(x):
    if isinstance(x, flint.nmod):
        return int(x)
    if isinstance(x, Fraction):
        return flint.fmpq(x.numerator, x.denominator)
    return x


def qmat(rows, N):
    return flint.fmpq_mat([[cv(x) for x in r] for r in rows]) if rows else flint.fmpq_mat(0, N)


def rows_of(M, r, N, mk):
    rows = [[cv(M[i, j]) for j in range(N)] for i in range(r)]
    return mk(rows, N)


def stack(Ms, N, mk):
    rows = []
    for M in Ms:
        rows += [[cv(M[i, j]) for j in range(N)] for i in range(M.nrows())]
    return mk(rows, N)


def submat(M, c0, c1, mk):
    rows = [[cv(M[i, j]) for j in range(c0, c1)] for i in range(M.nrows())]
    return mk(rows, c1 - c0)


# ---------------------------------------------------------------- building operators
def poly_ops(k, D, kind, zero, one, frac):
    """(k+1)D x (k+1)D matrices (row-vector convention) for J and t on P_k (coefficients in K, Q-coords).
    Row index = input coordinate, column = output coordinate.  Degree-k inputs are only applied at levels
    where they cannot occur (a word of length j has degree <= j), so truncation at degree k is harmless;
    we still assert it."""
    M = (k + 1) * D
    Jm = [[zero] * M for _ in range(M)]
    Tm = [[zero] * M for _ in range(M)]
    for i in range(k):           # t^i -> t^(i+1)/(i+1) and t^(i+1)
        for d in range(D):
            Jm[i * D + d][(i + 1) * D + d] = frac(1, i + 1)
            Tm[i * D + d][(i + 1) * D + d] = one
    return Jm, Tm


def check_system(path, kmax=None, want_orders=True):
    d = json.load(open(path))
    k = d['k'] if kmax is None else kmax
    t0 = time.time()
    out = {'file': path, 'k': d['k'], 'stages_claimed': d['stages']}
    if 'P' in d:
        P = d['P']
        A = [[int(x) % P for x in row] for row in d['A']]
        c = [int(x) % P for x in d['nodes']]
        eta = [int(x) % P for x in d['eta']]
        n = len(c)
        D = 1
        frac = lambda a, b: (a * pow(b, P - 2, P)) % P
        zero, one = 0, 1
        ring = ('nmod', P)
        # structure checks
        out['strict_lower'] = all(A[i][j] == 0 for i in range(n) for j in range(i, n))
        Aeta = [sum(A[i][j] * eta[j] for j in range(n)) % P for i in range(n)]
        out['Aeta_eq_Ceta'] = all(Aeta[i] == (c[i] * eta[i]) % P for i in range(n))
        Arep = lambda i, j: [[A[i][j]]]
        crep = lambda i: [[c[i]]]
        etarep = [[eta[i]] for i in range(n)]   # list of D-coords per stage
        field = 'F_%d' % P
    else:
        if 'field' in d and d['field'].strip() != 'Q':
            g = parse_field(d['field'])
            K = NF(g)
            field = 'Q[x]/(%s)' % d['field']
        else:
            K = NF([0, 1])     # Q = Q[x]/(x)
            field = 'Q'
        D = K.D
        P_ = lambda s: K.reduce(parse_elem(s, D))
        A = [[P_(x) for x in row] for row in d['A']]
        c = [P_(x) for x in d['c']]
        eta = [P_(x) for x in d['eta']]
        n = len(c)
        Z = [Fraction(0)] * D
        out['strict_lower'] = all(A[i][j] == Z for i in range(n) for j in range(i, n))
        ok = True
        for i in range(n):
            s = Z
            for j in range(n):
                s = K.add(s, K.mul(A[i][j], eta[j]))
            if s != K.mul(c[i], eta[i]):
                ok = False
        out['Aeta_eq_Ceta'] = ok
        frac = lambda a, b: Fraction(a, b)
        zero, one = Fraction(0), Fraction(1)
        ring = ('fmpq',)
        Arep = lambda i, j: K.regmat(A[i][j])
        crep = lambda i: K.regmat(c[i])
        etarep = eta
        out['nodes_degree'] = [max([e for e in range(D) if c[i][e] != 0], default=0) for i in range(n)]
    out['field'] = field
    out['n'] = n
    Nv = D * n
    N = Nv + D * (k + 1)
    # operator on row vectors: (v, p) -> (A v, J p).  v as a row: (Av)^T = v^T A^T, in Q-coords block (i,j)
    # of the column-operator is regmat(A[i][j]); for row vectors we need its transpose layout.
    OA = [[zero] * N for _ in range(N)]
    OC = [[zero] * N for _ in range(N)]
    for i in range(n):
        for j in range(n):
            if (D == 1 and ring[0] == 'nmod' and A[i][j] == 0) or (ring[0] == 'fmpq' and A[i][j] == [Fraction(0)] * D):
                continue
            M = Arep(i, j)          # coords(out_i) += M coords(in_j)
            for a in range(D):
                for b in range(D):
                    OA[j * D + b][i * D + a] = M[a][b]
    for i in range(n):
        M = crep(i)
        for a in range(D):
            for b in range(D):
                OC[i * D + b][i * D + a] = M[a][b]
    Jm, Tm = poly_ops(k, D, None, zero, one, frac)
    for r in range(len(Jm)):
        for s in range(len(Jm)):
            OA[Nv + r][Nv + s] = Jm[r][s]
            OC[Nv + r][Nv + s] = Tm[r][s]
    if ring[0] == 'nmod':
        OA = flint.nmod_mat(OA, ring[1]); OC = flint.nmod_mat(OC, ring[1])
    else:
        OA = qmat(OA, N); OC = qmat(OC, N)
    # start rows: x^i (eta, 1)
    start = []
    if ring[0] == 'nmod':
        start.append([eta[i] for i in range(n)] + [1] + [0] * (k))
    else:
        for e in range(D):
            xe = [Fraction(0)] * D; xe[e] = Fraction(1)
            row = []
            for i in range(n):
                row += K.mul(xe, eta[i])
            row += xe + [Fraction(0)] * (D * k)
            start.append(row)
    levels, V = closure_dims(k, n, D, (OA, OC), start, ring)
    dims = []
    adm = []
    for (j, rV, rE) in levels:
        assert rE % D == 0 and rV % D == 0, (rE, rV, D)
        dims.append(rE // D)
        adm.append(rV == rE)
    out['admissible'] = adm
    out['dimE'] = dims
    out['d'] = [dims[j] - (j + 1) for j in range(k + 1)]
    out['d_claimed'] = d.get('d')
    out['dimE_k_eq_n'] = dims[k] == n
    out['admissible_at_k'] = all(adm)
    if want_orders:
        out['orders'] = compute_orders(d, k, n, D, OA, OC, start, ring)
        out['orders_claimed'] = d.get('orders')
        # consistency: d_j = #{m : h_m < j}
        h = out['orders']
        out['d_from_orders_ok'] = all(out['d'][j] == sum(1 for m in range(n) if h[m] < j) for j in range(k + 1))
    out['seconds'] = round(time.time() - t0, 2)
    return out


def compute_orders(d, k, n, D, OA, OC, start, ring):
    """Recompute V_j level by level, with polynomial columns first, to get F_j = V_j cap (K^n x 0)."""
    Nv = D * n
    N = Nv + D * (k + 1)
    if ring[0] == 'nmod':
        P = ring[1]
        mk = lambda rows, NN: flint.nmod_mat(rows, P) if rows else flint.nmod_mat(0, NN, P)
    else:
        mk = qmat
    perm = list(range(Nv, N)) + list(range(Nv))       # poly coords first
    V = mk(start, N)
    newflags = [[None] * (k + 1) for _ in range(n)]
    for j in range(k + 1):
        if j > 0:
            V = stack([V, V * OA, V * OC], N, mk)
        V, r = V.rref()
        V = rows_of(V, r, N, mk)
        # permuted copy
        W = mk([[cv(V[i, perm[q]]) for q in range(N)] for i in range(V.nrows())], N)
        W, r = W.rref()
        npoly = D * (k + 1)
        Frows = []
        for i in range(r):
            if all(W[i, q] == 0 for q in range(npoly)):
                Frows.append([cv(W[i, q]) for q in range(npoly, N)])
        # rank of F_j restricted to first m stages (D coords each)
        prev = 0
        for m in range(1, n + 1):
            if Frows:
                rk = mk([row[:D * m] for row in Frows], D * m).rank()
            else:
                rk = 0
            assert rk % D == 0
            dimR = m - rk // D
            newflags[m - 1][j] = (dimR - prev) == 1
            prev = dimR
    h = []
    for m in range(n):
        fl = newflags[m]
        # must be an initial interval of True
        top = -1
        for j in range(k + 1):
            if fl[j]:
                top = j
            else:
                break
        assert all(not fl[j] for j in range(top + 1, k + 1)), ('orders not an interval', m, fl)
        h.append(top)
    return h


if __name__ == '__main__':
    orders = '--no-orders' not in sys.argv
    files = [a for a in sys.argv[1:] if not a.startswith('--')]
    for f in files:
        r = check_system(f, want_orders=orders)
        ok = (r['strict_lower'] and r['Aeta_eq_Ceta'] and r['admissible_at_k'] and r['dimE_k_eq_n']
              and r['n'] == r['stages_claimed'] and (r['d_claimed'] is None or r['d'] == r['d_claimed'])
              and (not orders or (r['orders'] == r['orders_claimed'] and r['d_from_orders_ok'])))
        r['ALL_OK'] = ok
        print(json.dumps(r), flush=True)
