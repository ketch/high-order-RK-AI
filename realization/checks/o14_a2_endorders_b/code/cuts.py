"""The three cuts Q (common-quartic 4x4 determinant, round3.md) and I (degree-69 prefix invariant,
interior/end_checks/README.md) written over an abstract commutative ring (own transcription).

Ring interface: objects with +, -, * and a function `sc(x, q)` multiplying by a rational q, plus `zero`, `one`.
"""
from fractions import Fraction as Fr
from forms import moment_coeffs


def moments(shape, c, R):
    """S_i(sh, c) = B(t^i, (t' - c) sh(t')) = sum_j sh_j (alpha_ij - c beta_ij), i = 1..7.
    shape: list of 5 ring elements; c: ring element.  Returns dict i -> ring element."""
    S = {}
    for i in range(1, 8):
        al, be = moment_coeffs(i)
        acc = R.zero()
        for j in range(5):
            acc = acc + R.sc(shape[j], al[j]) - R.sc(shape[j] * c, be[j])
        S[i] = acc
    return S


# --- polynomials in G with ring coefficients: lists (index = power of G) ---
def padd(a, b, R):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else R.zero()) + (b[i] if i < len(b) else R.zero()) for i in range(n)]


def psub(a, b, R):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else R.zero()) - (b[i] if i < len(b) else R.zero()) for i in range(n)]


def pmul(a, b, R):
    out = [R.zero() for _ in range(len(a) + len(b) - 1)]
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] = out[i + j] + x * y
    return out


def psc(a, q, R):
    return [R.sc(x, q) for x in a]


def det_small(m, R, mul=None):
    """Laplace expansion (for n <= 4), entries are ring elements or G-polys (mul given)."""
    n = len(m)
    mul = mul or (lambda x, y: x * y)
    if n == 1:
        return m[0][0]
    acc = None
    for c in range(n):
        sub = [row[:c] + row[c + 1:] for row in m[1:]]
        term = mul(m[0][c], det_small(sub, R, mul))
        if acc is None:
            acc = term if c % 2 == 0 else neg(term, R)
        else:
            acc = add(acc, term, R) if c % 2 == 0 else sub_(acc, term, R)
    return acc


def neg(x, R):
    if isinstance(x, list):
        return [R.zero() - y for y in x]
    return R.zero() - x


def add(x, y, R):
    return padd(x, y, R) if isinstance(x, list) else x + y


def sub_(x, y, R):
    return psub(x, y, R) if isinstance(x, list) else x - y


def I_parts(S, R, variant=None):
    """Return (F, Bq, D, E, J4) with F, Bq, D, E polynomials in G (lists), for the moment vector S (dict 1..7).
    I = Res_{7,12}(F, Bq) / (Res_{3,3}(D, E)^3 J4^15)."""
    # H_j = S_{j+1} - G S_j, j = 1..6, as G-polys
    H = {j: [S[j + 1], R.zero() - (R.sc(S[j], Fr(2)) if variant == 'G2' else S[j])] for j in range(1, 7)}
    Hank = [[H[1 + i + j] for j in range(4)] for i in range(3)]
    gm = lambda a, b: pmul(a, b, R)
    P = []
    for j in range(4):
        sub = [row[:j] + row[j + 1:] for row in Hank]
        dj = det_small(sub, R, gm)
        P.append(dj if j % 2 == 0 else neg(dj, R))
    # P_G(t) = sum_j P[j] t^j  (P[j] cubic in G)
    D = [R.zero()]
    E = [R.zero()]
    U = [R.zero()]
    V = [R.zero()]
    for j in range(4):
        # S(J^2 t^k) = S_{k+2}/((k+1)(k+2));  H(J t^k) = H_{k+1}/(k+1)
        D = padd(D, [x * S[j + 4] for x in psc(P[j], Fr(2, (j + 3) * (j + 4)), R)], R)
        E = padd(E, [x * S[j + 3] for x in psc(P[j], Fr(1, (j + 2) * (j + 3)), R)], R)
        U = padd(U, pmul(psc(P[j], Fr(1 if variant == 'U1' else 2, j + 3), R), H[j + 3], R), R)
        V = padd(V, pmul(psc(P[j], Fr(1, j + 2), R), H[j + 2], R), R)
    F = psub(pmul(D, V, R), pmul(E, U, R), R)
    # Bq = sum_i P_i(G) D^i E^(3-i)
    Dp = [[R.one()], D, pmul(D, D, R), pmul(pmul(D, D, R), D, R)]
    Ep = [[R.one()], E, pmul(E, E, R), pmul(pmul(E, E, R), E, R)]
    Bq = [R.zero()]
    for i in range(4):
        Bq = padd(Bq, pmul(P[i], pmul(Dp[i], Ep[3 - i], R), R), R)
    J4 = det_small([[S[1 + i + j] for j in range(4)] for i in range(4)], R)
    return F, Bq, D, E, J4


def sylvester(a, b, da, db, R):
    """Sylvester matrix of a (formal degree da) and b (formal degree db), coefficient lists ascending."""
    a = list(a) + [R.zero()] * (da + 1 - len(a))
    b = list(b) + [R.zero()] * (db + 1 - len(b))
    assert len(a) == da + 1 and len(b) == db + 1, 'degree exceeds formal degree'
    n = da + db
    M = []
    for i in range(db):
        row = [R.zero()] * n
        for k in range(da + 1):
            row[i + k] = a[da - k]
        M.append(row)
    for i in range(da):
        row = [R.zero()] * n
        for k in range(db + 1):
            row[i + k] = b[db - k]
        M.append(row)
    return M


def Q_cut(f, Sg, R):
    """Common-quartic 4x4 determinant (round3.md): a_i = f_{i+1}, m_i = S_{i+3}/((i+2)(i+3)), S = S(g, 1-w)."""
    a = f  # a_0..a_4
    m = [R.sc(Sg[i + 3], Fr(1, (i + 2) * (i + 3))) for i in range(5)]
    b = R.zero()
    for i in range(4):
        b = b - a[i] * m[i + 1]
    s = R.zero()
    for i in range(3):
        s = s + a[i] * m[i + 2]
    d = R.zero() - a[4] * s - a[3] * b
    a4 = a[4]
    Mt = [[m[0], m[1], m[2], a4 * m[3]],
          [m[1], m[2], m[3], a4 * m[4]],
          [m[2], m[3], m[4], b],
          [a4 * m[3], a4 * m[4], b, d]]
    return det_small(Mt, R)
