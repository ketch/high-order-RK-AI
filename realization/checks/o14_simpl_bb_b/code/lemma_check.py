"""Claim 4 (check B, own code): the round-nine objects are source independent.

(1) The six scalar rows d*l(V) = (J+1)V + beta*U with U_j = c^{j-1} n_j, w = cT, d = cD,
    U_0 = A.U, M_j = j w U_{j-1} - j U_j, M_0 = w G.U + B.U, V = M + (s-2)U,
    G_j = 54 A_j + (j+1) A_{j+1}, B_j = -j A_j, are exactly c^{j-1} times our moment rows
    (sources.row, sources.row1) once theta = sum A_j c^j n_j  (the first scale equation).
(2) The algebraic congruences behind the pole-of-w transformation:
    l(M) = w H(U) - (J-1) l(U) + (B.U) e_1 and J(M) = w P(U) - J^2 U (identities).
(3) h = det[U, M, lU, lM, HU, HM] is nonzero at the recorded places of the three sources [M].
"""
import sympy as sp
from moments import moment_forms
from sources import D, T, c, s, beta, a, row, row1, ialpha, cofactor_source

A, Gj, Fk = moment_forms()
Gv = [54 * A[j] + (j + 2) * (A[j + 1] if j + 1 < 6 else 0) for j in range(6)]  # G_1..G_6
Bv = [-(j + 1) * A[j] for j in range(6)]
# G.U should be (Jf(1) - kappa f_1)/c-coefficients, B.U the kappa f_1 coefficients
assert Gv == [Gj[j] - Fk[j] for j in range(6)], (Gv, [Gj[j] - Fk[j] for j in range(6)])
assert Bv == Fk
print('G_j = 54A_j + (j+1)A_{j+1} equals Jf(1) - kappa f_1 coefficients; B_j = -j A_j equals kappa f_1: yes')

w, d = sp.symbols('w d')


def vecs(Ulist, wv):
    """U = (U_1..U_6) -> dictionaries of the round-nine rows (index 1..6) and U_0, M_0."""
    U0 = sum(A[j] * Ulist[j] for j in range(6))
    Uf = [U0] + list(Ulist)                       # Uf[j] = U_j, j = 0..6
    M = [None] + [j * wv * Uf[j - 1] - j * Uf[j] for j in range(1, 7)]
    M[0] = wv * sum(Gv[j] * Ulist[j] for j in range(6)) + sum(Bv[j] * Ulist[j] for j in range(6))
    return Uf, M


def ell(V):
    return [j * V[j - 1] for j in range(1, 7)]


def Hop(V):
    return [sum(Gv[j - 1] * V[j] for j in range(1, 7))] + [j * (j - 1) * V[j - 2] for j in range(2, 7)]


def check_rows():
    n = sp.symbols('n1:7')
    Ul = [c**(j - 1) * n[j - 1] for j in range(1, 7)]
    Uf, M = vecs(Ul, c * T)
    V = [M[j] + (s - 2) * Uf[j] for j in range(7)]
    theta = sum(A[j - 1] * c**j * n[j - 1] for j in range(1, 7))
    nn = [theta] + list(n)
    for j in range(1, 7):
        lhs = c * D * j * V[j - 1] - (j + 1) * V[j] - beta * Uf[j]
        rhs = row(j, nn) if j >= 2 else row1(nn)
        diff = sp.expand(lhs - c**(j - 1) * rhs)
        assert diff == 0, (j, sp.factor(diff))
    print('(1) round-nine scalar rows = c^(j-1) x our moment rows j = 1..6 (theta = A.m): yes')


def check_congruences():
    U = sp.symbols('u1:7')
    Uf, M = vecs(list(U), w)
    lM = ell(M)
    lU = ell(Uf)
    HU = Hop(Uf)
    BU = sum(Bv[j] * U[j] for j in range(6))
    for j in range(6):
        rhs = w * HU[j] - j * lU[j] + (BU if j == 0 else 0)   # (J-1) at index j+1 is j
        assert sp.expand(lM[j] - rhs) == 0, j
    # J M = w P U - J^2 U with P = J l
    for j in range(1, 7):
        assert sp.expand(j * M[j] - (w * j * lU[j - 1] - j * j * Uf[j])) == 0
    print('(2) l(M) = w H(U) - (J-1) l(U) + (B.U) e_1 and J M = w P U - J^2 U: yes')


def hdet(nvals, cv, Tv, p):
    Ul = [cv**(j - 1) * nvals[j - 1] for j in range(1, 7)]
    Uf, M = vecs(Ul, cv * Tv)
    rows = [Ul, M[1:], ell(Uf), ell(M), Hop(Uf), Hop(M)]
    Mx = sp.Matrix(rows).applyfunc(lambda x: sp.Integer(x) % p if not isinstance(x, sp.Rational)
                                   else sp.Integer(x.p * pow(int(x.q), -1, p)) % p)
    return int(Mx.det()) % p


def modp(x, p):
    x = sp.Rational(x)
    return int(x.p) * pow(int(x.q), -1, p) % p


def check_h():
    p = 1009
    r = ialpha()
    Dv, Tv, cv = 2, 802, 320
    nv = [modp(sp.sympify(r['n'][j]).subs({D: Dv, T: Tv}), p) for j in range(1, 7)]
    print('(3) I-alpha place (p, D, T, c) = (1009, 2, 802, 320): h mod p =', hdet(nv, cv, Tv, p))
    for st, (av, Dv, cv) in (('Ib', (3, 28, 559)), ('IIa', (3, 33, 440))):
        r = cofactor_source(st)
        Tv = modp(r['T'].subs({a: av, D: Dv}), p)
        nv = [modp(sp.sympify(r['n'][j]).subs({a: av, D: Dv}), p) for j in range(1, 7)]
        print(f'(3) {st} place (p, a, D, c) = (1009, {av}, {Dv}, {cv}): T = {Tv}, h mod p =',
              hdet(nv, cv, Tv, p))


if __name__ == '__main__':
    check_rows()
    check_congruences()
    check_h()
