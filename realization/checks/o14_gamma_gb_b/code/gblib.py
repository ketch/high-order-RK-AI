"""CHECK B, gamma Gb: linear algebra over finite fields and the three right-end tests, own code (python-flint).

Polynomials are coefficient lists, entry j belongs to t^j (j = 0..n).  V_n = t P_{n-1} (no constant term).
Pairing B(f,g) = int_0^1 f(1-t) g(t) dt, so B(t^i,t^j) = i! j!/(i+j+1)!.
K = t - 27t^2 + 225t^3 - 825t^4 + 1485t^5 - 1287t^6 + 429t^7 spans the annihilator of V_6 in V_7 (asserted).

The tests are the necessary right-end conditions of ../../../one_more/order14_proof5/NOTES.md, Section 6
(testA, testB = Lemmas 1, 2 of ../../../one_more/order14_proof3/NOTES.md, testP), as restated in
../../../one_more/order14_gamma_p4/NOTES.md, Section 1:
  testA (right type A): U' = <J v0', (t-w') v0'>.  If U' is not inside t^2P, U' cap t^2P = <J v0'>, so its
        derivative v spans <v0'> and rank(U', v, t v) <= 3.
  testB (right type B): y is a root of Q(y) = det[(t-y)u1, (t-y)u2, J u1, J u2, K] (coordinates in U_7);
        if the kernel at y is a line a, u_s = a1 u1 + a2 u2, u_p = a3 u1 + a4 u2 nonzero and independent,
        then rank(u_p, J u_s, K, J u_p, t u_p) <= 4  (Lemma 2 (i));  parallel: Lemma 2 (ii);
        anything else: EXAMINE.
  testP (right end in P4): K/(t-Y) lies in U for a root Y of K/t.
Every function returns, besides the verdict, the ranks it used, so that the caller can check that each rank is
the maximal one (needed for the transfer to characteristic 0)."""
from math import factorial
from flint import fq_default_ctx, fq_default_poly_ctx, nmod_poly

KC = [0, 1, -27, 225, -825, 1485, -1287, 429]       # entry j: coefficient of t^j


class Field:
    """F_{p^e} with flint; elements of F_p are embedded with F(int)."""
    def __init__(self, p, e=1):
        self.p, self.e = p, e
        self.F = fq_default_ctx(p, e)
        self.Px = fq_default_poly_ctx(self.F)
        self.zero, self.one = self.F(0), self.F(1)

    def __call__(self, x):
        if isinstance(x, int):
            return self.F(x % self.p)
        return self.F(x)

    def frac(self, a, b):
        return self(a) / self(b)

    # ---- linear algebra (rows are lists of field elements)
    def rref(self, M):
        M = [list(r) for r in M]
        r, piv = 0, []
        ncol = len(M[0]) if M else 0
        for j in range(ncol):
            i = next((i for i in range(r, len(M)) if M[i][j] != 0), None)
            if i is None:
                continue
            M[r], M[i] = M[i], M[r]
            inv = 1 / M[r][j]
            M[r] = [inv * x for x in M[r]]
            for i2 in range(len(M)):
                if i2 != r and M[i2][j] != 0:
                    f = M[i2][j]
                    M[i2] = [x - f * y for x, y in zip(M[i2], M[r])]
            piv.append(j)
            r += 1
        return M[:r], piv

    def rank(self, M):
        return len(self.rref(M)[1]) if M else 0

    def rightker(self, M, n):
        """basis of {x : M x = 0}, x of length n"""
        if not M:
            return [[self.one if i == j else self.zero for j in range(n)] for i in range(n)]
        R, piv = self.rref(M)
        out = []
        for j in range(n):
            if j in piv:
                continue
            v = [self.zero] * n
            v[j] = self.one
            for i, pj in enumerate(piv):
                v[pj] = -R[i][j]
            out.append(v)
        return out

    def leftker(self, M):
        """basis of {a : sum_i a_i M[i] = 0}"""
        n = len(M)
        MT = [[M[i][j] for i in range(n)] for j in range(len(M[0]))]
        return self.rightker(MT, n)

    def det(self, M):
        M = [list(r) for r in M]
        n = len(M)
        d = self.one
        for j in range(n):
            i = next((i for i in range(j, n) if M[i][j] != 0), None)
            if i is None:
                return self.zero
            if i != j:
                M[i], M[j] = M[j], M[i]
                d = -d
            d = d * M[j][j]
            inv = 1 / M[j][j]
            for i2 in range(j + 1, n):
                if M[i2][j] != 0:
                    f = M[i2][j] * inv
                    M[i2] = [x - f * y for x, y in zip(M[i2], M[j])]
        return d

    # ---- polynomials in t
    def pad(self, f, n):
        f = list(f)
        assert all(x == 0 for x in f[n:]), 'degree too high'
        return (f + [self.zero] * n)[:n]

    def J(self, f):            # integral from 0
        return [self.zero] + [x / self(j + 1) for j, x in enumerate(f)]

    def T(self, f):            # multiplication by t
        return [self.zero] + list(f)

    def D(self, f):            # derivative
        return [self(j) * x for j, x in enumerate(f)][1:]

    def lin(self, *terms):     # sum a_i f_i
        n = max(len(f) for _, f in terms)
        out = [self.zero] * n
        for a, f in terms:
            for j, x in enumerate(f):
                out[j] = out[j] + a * x
        return out

    def mul(self, f, g):
        out = [self.zero] * (len(f) + len(g) - 1)
        for i, x in enumerate(f):
            for j, y in enumerate(g):
                out[i + j] = out[i + j] + x * y
        return out

    def K(self):
        return [self(x) for x in KC]

    def pairing_matrix(self, M, n):
        """rows f in M (polynomials), columns t^1..t^n: B(f, t^j)"""
        G = [[self.frac(factorial(i) * factorial(j), factorial(i + j + 1)) for j in range(1, n + 1)]
             for i in range(0, 8)]
        out = []
        for f in M:
            assert f[0] == 0
            out.append([sum((f[i] * G[i][j] for i in range(1, len(f))), self.zero) for j in range(n)])
        return out

    def roots(self, coeffs):
        """all roots in this field of the polynomial with coefficients coeffs (entry i: x^i), with multiplicities"""
        P = self.Px(list(coeffs))
        return [(r, m) for r, m in P.roots()]


def check_K(F):
    """K annihilates V_6 under B and has a nonzero linear term"""
    K = F.K()
    G = F.pairing_matrix([[F.zero] * i + [F.one] for i in range(1, 7)], 7)   # rows t^1..t^6, columns t^1..t^7
    return all(sum((G[i][j] * K[j + 1] for j in range(7)), F.zero) == 0 for i in range(6)) and K[1] != 0


def testA(F, Up):
    """Up: basis of U' (two polynomials in V_6, length 7).  Returns (verdict, info)."""
    lin_coef = [u[1] for u in Up]
    if all(x == 0 for x in lin_coef):
        return 'EXAMINE (U\' inside t^2P)', {}
    e = F.lin((lin_coef[1], Up[0]), (-lin_coef[0], Up[1]))     # in U' cap t^2P, nonzero since Up independent
    assert e[1] == 0 and any(x != 0 for x in e)
    v = F.D(e)                                                 # = c v0' if right type A
    rows = [F.pad(x, 7) for x in (Up[0], Up[1], v, F.T(v))]
    r = F.rank(rows)
    return r <= 3, {'rank(U\',v,tv)': r}


def quadratic_B(F, U, U7):
    """coefficients (Q0, Q1, Q2) of Q(y) = det[(t-y)u1, (t-y)u2, J u1, J u2, K] in pivot coordinates of U7,
    plus the coordinate map.  Q is computed by interpolation at y = 0, 1, 2 and checked at y = 3, 4, 5."""
    K = F.K()
    B7, piv = F.rref([F.pad(x, 8) for x in U7])
    assert len(piv) == 5
    for x in list(U) + [F.T(u) for u in U] + [F.J(u) for u in U] + [K]:
        assert F.rank(B7 + [F.pad(x, 8)]) == 5, 'vector not in U_7'
    co = lambda x: [F.pad(x, 8)[j] for j in piv]

    def rows(y):
        return [co(F.lin((F.one, F.T(u)), (-y, u))) for u in U] + [co(F.J(u)) for u in U] + [co(K)]
    d0, d1, d2 = [F.det(rows(F(i))) for i in (0, 1, 2)]
    Q2 = (d2 - F(2) * d1 + d0) / F(2)
    Q1 = d1 - d0 - Q2
    Q0 = d0
    for i in (3, 4, 5):
        y = F(i)
        assert F.det(rows(y)) == Q0 + Q1 * y + Q2 * y * y, 'Q is not of degree <= 2'
    return (Q0, Q1, Q2), rows, co


def testB_at(F, U, rows, y):
    """the Lemma 2 test at one root y.  Returns (verdict, info)."""
    K = F.K()
    M = rows(y)
    ker = F.leftker(M)
    info = {'rank5x5': 5 - len(ker)}
    if len(ker) != 1:
        return 'EXAMINE kernel dim %d' % len(ker), info
    a = ker[0]
    us = F.lin((a[0], U[0]), (a[1], U[1]))
    up = F.lin((a[2], U[0]), (a[3], U[1]))
    info['a1a4-a2a3'] = a[0] * a[3] - a[1] * a[2]
    if all(x == 0 for x in us) or all(x == 0 for x in up):
        return 'EXAMINE u = 0', info
    if F.rank([F.pad(us, 8), F.pad(up, 8)]) == 2:
        r = F.rank([F.pad(x, 8) for x in (up, F.J(us), K, F.J(up), F.T(up))])
        info['branch'] = 'independent'
        info['rank(up,Jus,K,Jup,tup)'] = r
        return r <= 4, info
    info['branch'] = 'parallel'
    ok = all(F.rank([F.pad(x, 8) for x in (F.J(w), us, K, F.J(us))]) <= 3 for w in U)
    return ok, info


def quotient_K(F, Y):
    """K/(t-Y) for a root Y of K/t, as a polynomial (entry j: t^j)"""
    K = F.K()
    # K/t = sum_{j=1}^7 KC[j] t^{j-1}; synthetic division by (t - Y)
    a = [F.zero] * 6
    a[5] = K[7]
    for j in range(5, 0, -1):
        a[j - 1] = K[j + 1] + Y * a[j]
    assert K[1] + Y * a[0] == 0, 'Y is not a root of K/t'
    return [F.zero] + a          # t * (K/t)/(t-Y)


def testP_at(F, U, Y):
    g = quotient_K(F, Y)
    r = F.rank([F.pad(x, 8) for x in list(U) + [g]])
    return r <= 2, {'rank(U,K/(t-Y))': r}


def factor_degrees(p, coeffs):
    """degrees (with multiplicity) of the irreducible factors over F_p"""
    P = nmod_poly([c % p for c in coeffs], p)
    return [(f.degree(), m) for f, m in P.factor()[1]]
