"""N3 Lemmas 1 and 2 (realization/one_more/order14_proof3/NOTES.md, Section 2) on genuine local configurations.

Model (own derivation, NOTES.md Section 3): a right half of the 24-stage tableau, reflected, is a 12-stage tableau H
(physical scale, eta = 1).  A left column x vanishing on stages 1..12 is, after reversal, a row rho on the 12 stages of
H; if x has polynomial f, then rho . col(w) = B(f, poly(w)) for every word w of H with |x| + |w| <= 13, where
B(f,g) = int_0^1 f(t) g(1-t) dt.  Left A <-> rho -> rho A_H, left C <-> rho -> rho (I - C_H).  The left middle block
S = stages 13, 14, 15 is H's stages 12', 11', 10'.  The left data used by the lemmas are
U = U_6(12) = Ann_{V_6}(U'_7(12)) and U_7 = U_7(12) = Ann_{V_7}(U'_6(12)) (all cuts), computed from H alone.
"""
from fq import Fq, KC

NST = 12


class Half:
    def __init__(s, F, A, C, L=7):
        s.F = F
        s.A = [[a % F.q for a in r] for r in A]
        s.C = [c % F.q for c in C]
        n = len(C)
        assert n == NST
        q = F.q
        # words of length 0..L: (length, poly t^0.., column)
        lev = [([1], [1] * n)]
        s.words = [(0, [1], [1] * n)]
        for l in range(1, L + 1):
            new = []
            for p, v in lev:
                new.append((F.J(p), [sum(s.A[i][j] * v[j] for j in range(i)) % q for i in range(n)]))
                new.append((F.T(p), [c * a % q for c, a in zip(s.C, v)]))
            lev = new
            s.words += [(l, p, v) for p, v in new]

    def Fk(s, k):
        """basis of F_k (columns with polynomial 0), in rref by stages"""
        F = s.F
        M = [F.pad(p, k + 1) + v for l, p, v in s.words if l <= k]
        R, pv = F.rref(M)
        cols = [r[k + 1:] for r, p in zip(R, pv) if p > k]
        return F.rref(cols)

    def pivF(s, k):
        return [p + 1 for p in s.Fk(k)[1]]

    def Up(s, k, st):
        """U'_k(st): polynomials (t^0..t^k) of the columns of E_k that vanish on stages 1..st"""
        F = s.F
        M = [v[:st] + F.pad(p, k + 1) for l, p, v in s.words if l <= k]
        R, pv = F.rref(M)
        return [r[st:] for r, p in zip(R, pv) if p >= st]

    def rho(s, f, L):
        """the row on H's stages with rho . col(w) = B(f, poly(w)) for |w| <= L; asserts existence and uniqueness"""
        F = s.F
        eqs = [v + [(-F.B(f, p)) % F.q] for l, p, v in s.words if l <= L]
        K = F.ker(eqs, NST + 1)
        P = [x for x in K if x[NST]]
        assert len(K) == 1 and len(P) == 1, 'row for f not unique or not existing (%d, %d)' % (len(K), len(P))
        iv = F.inv(P[0][NST])
        return [a * iv % F.q for a in P[0][:NST]]


def ann(F, G, deg_f):
    """f in V_{deg_f} (t^1..t^deg_f) with B(f, g) = 0 for all g in G; returned as lists t^0..t^deg_f"""
    rows = []
    for g in G:
        rows.append([F.B([0] * i + [1], g) for i in range(1, deg_f + 1)])
    return [[0] + v for v in F.ker(rows, deg_f)]


def coords(F, basis, v, n):
    """coordinates of v in span(basis) (basis: independent vectors); asserts membership"""
    sol = F.solve_left([F.pad(b, n) for b in basis], F.pad(v, n))
    assert sol is not None, 'not in span'
    return sol[0]


def quad_roots(F, Q):
    """roots in F_q of d0 + d1 y + d2 y^2 (Q = [d0, d1, d2]); None if Q = 0"""
    q = F.q
    Q = [a % q for a in Q] + [0] * (3 - len(Q))
    d0, d1, d2 = Q
    if not any(Q):
        return None
    if d2 == 0:
        return [] if d1 == 0 else [(-d0) * F.inv(d1) % q]
    disc = (d1 * d1 - 4 * d2 * d0) % q
    r = sqrt_mod(disc, q)
    if r is None:
        return []
    return sorted({(-d1 + r) * F.inv(2 * d2) % q, (-d1 - r) * F.inv(2 * d2) % q})


def sqrt_mod(a, p):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    # Tonelli-Shanks
    Q, S = p - 1, 0
    while Q % 2 == 0:
        Q //= 2
        S += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    M, c, t, R = S, pow(z, Q, p), pow(a, Q, p), pow(a, (Q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(c, 1 << (M - i - 1), p)
        M, c, t, R = i, b * b % p, t * b * b % p, R * b % p
    return R


class LeftData:
    """(U, U_7) of a left end, with coordinates in U_7 and the five vectors of Lemma 1"""

    def __init__(s, F, U, U7):
        s.F = F
        s.K = [a % F.q for a in KC]
        s.U = [F.pad(u, 8) for u in U]
        R, pv = F.rref([F.pad(v, 8) for v in U7])
        assert len(pv) == 5, 'dim U_7 = %d' % len(pv)
        s.U7, s.pv = R, pv
        for x in s.U + [F.T(u) for u in s.U] + [F.J(u) for u in s.U] + [s.K]:
            assert s.inU7(x), 'U + tU + JU + <K> not inside U_7'

    def inU7(s, v):
        F = s.F
        v = F.pad(v, 8)
        return F.rank(s.U7 + [v]) == 5

    def co(s, v):
        v = s.F.pad(v, 8)
        return [v[j] for j in s.pv]

    def rows5(s, y):
        """coordinates of (t-y)u1, (t-y)u2, J u1, J u2, K; y = None: u1, u2 in place of (t-y)u (y = infinity)"""
        F = s.F
        u1, u2 = s.U
        sh = [s.co(u) for u in (u1, u2)] if y is None else [s.co(F.shift(u, y)) for u in (u1, u2)]
        return sh + [s.co(F.J(u1)), s.co(F.J(u2)), s.co(s.K)]

    def quad(s):
        F = s.F
        d = [F.det(s.rows5(y)) for y in range(4)]
        q = F.q
        i2 = F.inv(2)
        d0 = d[0]
        q2 = ((d[2] - 2 * d[1] + d[0]) * i2) % q
        q1 = (d[1] - d[0] - q2) % q
        assert (d0 + 3 * q1 + 9 * q2 - d[3]) % q == 0, 'q(y) is not of degree <= 2'
        return [d0, q1, q2]

    def us_up(s, a):
        F = s.F
        u1, u2 = s.U
        return F.lin((a[0], u1), (a[1], u2)), F.lin((a[2], u1), (a[3], u2))

    # the conditions of Lemma 2
    def cond_i(s, us, up):
        F = s.F
        return F.rank([F.pad(x, 8) for x in (up, F.J(us), s.K, F.J(up), F.T(up))]) <= 4

    def cond_ii_w(s, us, w):
        F = s.F
        return F.rank([F.pad(x, 8) for x in (F.J(w), us, s.K, F.J(us))]) <= 3

    def cond_ii_joint(s, us):
        F = s.F
        return F.rank([F.pad(x, 8) for x in (F.J(s.U[0]), F.J(s.U[1]), us, s.K, F.J(us))]) <= 3


# ---- transcriptions of the implemented tests (logic only; own code) ----

def testB_ends(D):
    """decision logic of realization/one_more/order14_proof5/ends.py testB (= order14_gamma_p4/p4lib.py testB
    over a field that contains the roots): list of verdicts per root (True: may fit, False: fails, str: EXAMINE)"""
    F = D.F
    Q = D.quad()
    if not any(Q):
        return ['EXAMINE q=0']
    ys = ([None] if Q[2] == 0 else []) + quad_roots(F, Q)
    if Q[2] and len(quad_roots(F, Q)) == 0:
        return ['field too small']
    out = []
    for y in ys:
        M = D.rows5(y)
        N = F.lker(M)
        if len(N) != 1:
            out.append('EXAMINE kernel %d' % len(N))
            continue
        us, up = D.us_up(N[0])
        if F.iszero(us) or F.iszero(up):
            out.append('EXAMINE u=0 (%s)' % ('us' if F.iszero(us) else 'up'))
            continue
        if F.rank([us, up]) == 2:
            out.append(D.cond_i(us, up))
        else:
            out.append(all(D.cond_ii_w(us, w) for w in D.U))
    return out


def testB_gb(D):
    """decision logic of cgpt/order14-24/bb/gb/check.py (part B), over a field that contains the roots:
    returns 'excluded' only if Q has degree 2 and two distinct roots, some cofactor column gives independent
    u_s, u_p at both roots, and the five-vector rank of Lemma 2 (i) is 5 at both roots"""
    F = D.F
    Q = D.quad()
    if Q[2] % F.q == 0:
        return 'not excluded: degree of Q < 2 (check.py asserts degree 2)'
    ys = quad_roots(F, Q)
    if len(ys) != 2:
        return 'not excluded: Q not squarefree or not split (check.py asserts squarefree)'
    for j in range(5):
        cols = []
        for y in ys:
            M = D.rows5(y)
            a = [(-1) ** i * F.det([[M[r][c] for c in range(5) if c != j] for r in range(5) if r != i]) for i in range(5)]
            cols.append(a)
        if all((a[0] * a[3] - a[1] * a[2]) % F.q for a in cols):
            break
    else:
        return 'not excluded: no cofactor column with independent u_s, u_p (check.py raises)'
    fails = []
    for y, a in zip(ys, cols):
        M = D.rows5(y)
        assert not any(sum(a[i] * M[i][c] for i in range(5)) % F.q for c in range(5)), 'cofactor column is not a relation'
        us, up = D.us_up(a)
        fails.append(not D.cond_i(us, up))
    return 'excluded' if all(fails) else 'not excluded: Lemma 2 (i) holds at a root'
