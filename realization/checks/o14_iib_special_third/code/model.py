"""Own derivation of the II-beta source equations from writeup/order14 (sections 6 and 7).

Notation (write-up -> here):  varkappa -> k, chi -> X, Omega_2 -> D, Omega_1 -> T, sigma -> s,
varphi -> b, xi -> c, nu_j -> n[j], upsilon -> u, Delta -> Delta, E -> cubic in D.

Everything here is symbolic (SymPy, exact over Q).  No code from cgpt/ is used.
"""
import sympy as sp

k, X, D, T, s, b, c = sp.symbols('k X D T s b c')

# theta_j of eq. (bb-theta): m_0(f) = sum theta_j m_j(f).  Recomputed below in check_theta().
THETA = [None, 54, -675, 3300, -7425, 7722, -3003]


def check_theta():
    """m_0(f)=sum f_i/((i+1)(i+2)); m_j(f)=sum_i f_i i! j!/(i+j+2)!  (prop. bb-plane(c)).
    theta = v M^{-1} with M_{ij} = i! j!/(i+j+2)!, v_i = 1/((i+1)(i+2))."""
    f = sp.factorial
    M = sp.Matrix(6, 6, lambda i, j: f(i + 1) * f(j + 1) / f(i + j + 4))
    v = sp.Matrix(1, 6, lambda _, i: sp.Rational(1, (i + 2) * (i + 3)))
    th = v * M.inv()
    return [int(x) for x in th]


def moments():
    """Primitive normalized moments nu_1..nu_6 of section 7 (polynomials in k, X)."""
    psi = {j: sp.cancel((k**(j - 1) - k**2 * (6 * k**2 - 15 * k + 10)) / (k - 1)) for j in range(1, 7)}
    A = {1: sp.Integer(1)}
    B = {1: sp.Integer(0)}
    for j in range(1, 6):
        A[j + 1] = sp.expand(X * A[j])
        B[j + 1] = sp.expand(X * B[j] + psi[j])
    Lam = lambda v: 4 * v[6] - (9 + 6 * k) * v[5] + (5 + 15 * k) * v[4] - 10 * k * v[3]
    LA, LB = sp.expand(Lam(A)), sp.expand(Lam(B))
    return [None] + [sp.expand(A[j] * LB - B[j] * LA) for j in range(1, 7)]


DELTA = k * (6 * X**2 - 15 * X + 10) - 4 * X**3 + 9 * X**2 - 5 * X


def rows(n, n0=None):
    """The six scalar equations (eq. bb-rows for j=2..6, and row 1), as derived in NOTES.md.

    With m_j(f) = c^j n_j and r_j := m_j(phi)/c^j,  phi = D_{omega1} f + s f:
       r_j = j T n_{j-1} - (j+2-s) n_j   (1<=j<=6),  r_0 = m_0(phi) = sum theta_j c^j r_j,
    and m_j((D_{omega2}+1)phi) = b m_j(f) reads, after division by c^j,
       j D r_{j-1} - (j+1) r_j - b n_j = 0      (1<=j<=6).
    For j>=2 this is eq. (bb-rows) (checked in check_rows_match()).
    n0 = sum theta_j c^j n_j.  Returns the list [row1, ..., row6]."""
    if n0 is None:
        n0 = sum(THETA[j] * c**j * n[j] for j in range(1, 7))
    nn = [n0] + list(n[1:])
    r = [None] * 7
    for j in range(1, 7):
        r[j] = j * T * nn[j - 1] - (j + 2 - s) * nn[j]
    r[0] = sum(THETA[j] * c**j * r[j] for j in range(1, 7))
    return [sp.expand(j * D * r[j - 1] - (j + 1) * r[j] - b * nn[j]) for j in range(1, 7)]


def rows_writeup(n):
    """eq. (bb-rows), j = 2..6, literally as printed in the write-up, nu_0 = sum theta_j c^j nu_j."""
    n0 = sum(THETA[j] * c**j * n[j] for j in range(1, 7))
    nn = [n0] + list(n[1:])
    out = []
    for j in range(2, 7):
        out.append(sp.expand(j * (j - 1) * D * T * nn[j - 2] + j * (D * s - (j + 1) * (D + T)) * nn[j - 1]
                             + ((j + 1) * (j + 2 - s) - b) * nn[j]))
    return out


def check_rows_match(n):
    R = rows(n)
    W = rows_writeup(n)
    return all(sp.expand(R[j - 1] + W[j - 2]) == 0 or sp.expand(R[j - 1] - W[j - 2]) == 0 for j in range(2, 7))


def high_linear_system(n):
    """Rows j=3..6 are linear in (T, s, b, 1) with coefficients polynomial in D, k, X.
    Returns the 4x4 matrix (rows j=3..6, columns T, s, b, const)."""
    R = rows(n)
    M = []
    for j in range(3, 7):
        e = sp.Poly(R[j - 1], T, s, b)
        row = []
        for mon in [(1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, 0)]:
            row.append(sp.expand(e.coeff_monomial(mon)))
        # sanity: no other monomials
        assert set(e.monoms()) <= {(1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, 0)}, e.monoms()
        M.append(row)
    return sp.Matrix(M)
