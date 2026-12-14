"""The determinant Xi and the reflected trace Psi of the write-up (lem:bb-det, sec. bb-pairing), computed
from their definitions with polynomials in t (coefficient vectors, degrees 0..7) over any coefficient
ring that supports +, -, * and division by its units (here: exact Laurent series, series.LS).  Own code.

  B(p, q) = int_0^1 p(t) q(1-t) dt,  B(t^i, t^j) = i! j!/(i+j+1)!;  H(a, g) = B(a', g) - a_1 g_1 / 56;
  K = t - 27t^2 + 225t^3 - 825t^4 + 1485t^5 - 1287t^6 + 429t^7;
  m_j(f) = B(Jf, t^j) = c^j nu_j (j = 1..6) determines f in V_6;
  phi = (t - w1) f' + w1 f_1 K' + s f,  w1 = 1 - c T,  phi_* = phi + (2 - s) f;
  Xi = det[ B(Jf,.), B(J phi_*,.), B(f,.), B(phi_*,.), H(., f), H(., phi_*) ](t^1..t^6) / c^6;
  U~ = Ann_{V6}(f, phi, Jf, J phi);  L~ = T~ H~^{-1};  S~ g = t g' + g - (L~ g)' + (L~ g)_1 K';
  Psi = det( tr(L~ S~) I - tr(S~) L~ ).
"""
from fractions import Fraction
from math import factorial

KPOLY = [0, 1, -27, 225, -825, 1485, -1287, 429]
DEG = 8   # coefficient vectors of length 8 (degrees 0..7)


def G(i, j):
    return Fraction(factorial(i) * factorial(j), factorial(i + j + 1))


def Minv():
    """inverse of M_ij = i! j!/(i+j+2)!, i, j = 1..6 (exact)."""
    import sympy as sp
    M = sp.Matrix(6, 6, lambda i, j: sp.Rational(factorial(i + 1) * factorial(j + 1), factorial(i + j + 4)))
    Mi = M.inv()
    return [[Fraction(int(sp.Rational(Mi[i, j]).p), int(sp.Rational(Mi[i, j]).q)) for j in range(6)] for i in range(6)]


MINV = Minv()


class PolyOps:
    def __init__(self, zero):
        self.zero = zero

    def vec(self):
        return [self.zero] * DEG

    def deriv(self, p):
        out = self.vec()
        for i in range(1, DEG):
            out[i - 1] = p[i] * i
        return out

    def times_t(self, p):
        out = self.vec()
        for i in range(DEG - 1):
            out[i + 1] = p[i]
        assert not _nz(p[DEG - 1])
        return out

    def J(self, p):
        out = self.vec()
        for i in range(DEG - 1):
            out[i + 1] = p[i] * Fraction(1, i + 1)
        assert not _nz(p[DEG - 1])
        return out

    def add(self, p, q):
        return [a + b for a, b in zip(p, q)]

    def scal(self, s, p):
        return [s * a for a in p]

    def B(self, p, q):
        acc = self.zero
        for i in range(DEG):
            if not _nz(p[i]):
                continue
            for j in range(DEG):
                if _nz(q[j]):
                    acc = acc + p[i] * q[j] * G(i, j)
        return acc

    def Bmono(self, p, j):
        acc = self.zero
        for i in range(DEG):
            if _nz(p[i]):
                acc = acc + p[i] * G(i, j)
        return acc

    def H(self, a, g):
        return self.B(self.deriv(a), g) - a[1] * g[1] * Fraction(1, 56)


def _nz(x):
    """False only for an exact zero (Python 0 or an LS with no coefficients and huge precision)."""
    if isinstance(x, (int, Fraction)):
        return x != 0
    return bool(x.co) or x.prec < 10**5


def det(M, one):
    """determinant by Gaussian elimination with pivot of least valuation (LS entries)."""
    n = len(M)
    M = [row[:] for row in M]
    d = one
    for col in range(n):
        best, bi = None, None
        for r in range(col, n):
            x = M[r][col]
            if x.co and (best is None or x.val < best):
                best, bi = x.val, r
        if bi is None:
            raise ArithmeticError('no pivot with known nonzero leading coefficient')
        if bi != col:
            M[col], M[bi] = M[bi], M[col]
            d = -d
        piv = M[col][col]
        d = d * piv
        pinv = piv.inv()
        for r in range(col + 1, n):
            f = M[r][col] * pinv
            for cc in range(col + 1, n):
                M[r][cc] = M[r][cc] - f * M[col][cc]
    return d


def solve_kernel(R, one, zero):
    """basis of the kernel of a 4x6 matrix R (LS entries): 2 vectors of length 6."""
    m, n = len(R), len(R[0])
    A = [row[:] for row in R]
    piv_cols = []
    row = 0
    for col in range(n):
        if row == m:
            break
        best, bi = None, None
        for r in range(row, m):
            x = A[r][col]
            if x.co and (best is None or x.val < best):
                best, bi = x.val, r
        if bi is None:
            continue
        # choose the column whose best pivot has least valuation among remaining? keep simple
        A[row], A[bi] = A[bi], A[row]
        pinv = A[row][col].inv()
        A[row] = [x * pinv for x in A[row]]
        for r in range(m):
            if r != row:
                f = A[r][col]
                A[r] = [x - f * y for x, y in zip(A[r], A[row])]
        piv_cols.append(col)
        row += 1
    assert row == m, 'rank < 4'
    free = [c for c in range(n) if c not in piv_cols]
    basis = []
    for fc in free:
        v = [zero] * n
        v[fc] = one
        for r, pc in enumerate(piv_cols):
            v[pc] = -A[r][fc]
        basis.append(v)
    return basis, piv_cols


def compute(nu, c, T, s, one, zero, want_psi=True, check=True):
    """nu: list nu_1..nu_6 (index 1..6); c, T, s: ring elements.  Returns dict with Xi, Psi."""
    P = PolyOps(zero)
    m = [None] + [c**j * nu[j] for j in range(1, 7)]
    f = P.vec()
    for i in range(6):
        acc = zero
        for j in range(6):
            acc = acc + m[j + 1] * MINV[i][j]
        f[i + 1] = acc
    w1 = one - c * T
    fp = P.deriv(f)
    Kp = P.deriv(KPOLY)
    tfp = P.times_t(fp)
    phi = [tfp[i] - w1 * fp[i] + w1 * f[1] * Kp[i] + s * f[i] for i in range(DEG)]
    phis = [phi[i] + (2 - s) * f[i] for i in range(DEG)]
    Jf, Jphis, Jphi = P.J(f), P.J(phis), P.J(phi)
    mono = []
    for j in range(1, 7):
        e = [0] * DEG
        e[j] = 1
        mono.append(e)
    rows = []
    for a in (Jf, Jphis, f, phis):
        rows.append([P.Bmono(a, j) for j in range(1, 7)])
    rows.append([P.H(mono[j - 1], f) for j in range(1, 7)])
    rows.append([P.H(mono[j - 1], phis) for j in range(1, 7)])
    Xi = det(rows, one) * (c**6).inv()
    out = {'Xi': Xi}
    if not want_psi:
        return out
    R4 = [[P.Bmono(a, j) for j in range(1, 7)] for a in (f, phi, Jf, Jphi)]
    basis, piv = solve_kernel(R4, one, zero)
    gs = []
    for vec in basis:
        g = P.vec()
        for j in range(6):
            g[j + 1] = vec[j]
        gs.append(g)
    As = [f, phi]
    Hm = [[P.H(As[i], gs[l_]) for l_ in range(2)] for i in range(2)]
    Tm = [[P.B(P.times_t(P.deriv(gs[j])), As[i]) for j in range(2)] for i in range(2)]
    dH = Hm[0][0] * Hm[1][1] - Hm[0][1] * Hm[1][0]
    dHi = dH.inv()
    Hinv = [[Hm[1][1] * dHi, -Hm[0][1] * dHi], [-Hm[1][0] * dHi, Hm[0][0] * dHi]]

    def mm(X_, Y_):
        return [[X_[i][0] * Y_[0][j] + X_[i][1] * Y_[1][j] for j in range(2)] for i in range(2)]
    Lam = mm(Hinv, Tm)
    Sg = []
    for j in range(2):
        Lg = [Lam[0][j] * gs[0][i] + Lam[1][j] * gs[1][i] for i in range(DEG)]
        Lgp = P.deriv(Lg)
        tg = P.times_t(P.deriv(gs[j]))
        Sg.append([tg[i] + gs[j][i] - Lgp[i] + Lg[1] * Kp[i] for i in range(DEG)])
    Sm = [[P.H(As[i], Sg[j]) for j in range(2)] for i in range(2)]
    Sig = mm(Hinv, Sm)
    LS_ = mm(Lam, Sig)
    trLS = LS_[0][0] + LS_[1][1]
    trS = Sig[0][0] + Sig[1][1]
    Mx = [[trLS - trS * Lam[0][0], -trS * Lam[0][1]], [-trS * Lam[1][0], trLS - trS * Lam[1][1]]]
    Psi = Mx[0][0] * Mx[1][1] - Mx[0][1] * Mx[1][0]
    out['Psi'] = Psi
    out['detH'] = dH
    if check:
        # S~ g must lie in U~: the four functionals vanish on S~ g_j (to the known precision)
        res = []
        for j in range(2):
            for a in (f, phi, Jf, Jphi):
                x = P.B(a, Sg[j])
                res.append(x)
        out['Sg_residuals'] = res
    return out
