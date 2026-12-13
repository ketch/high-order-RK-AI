"""Own exact checks (SymPy) of two ingredients of J_4 != 0 (end_checks/README.md, "Removing the
rank-three Hankel factor").
  H1 [X] J_4 = det(S_{1+i+j})_{i,j<4} is irreducible over Q, has degree 1 in S_7, and its S_7 coefficient
     is J_3 = det(S_{1+i+j})_{i,j<3} (so the direction e_7 is transverse to J_4 = 0 where J_3 != 0).
  H2 [X] In ordinary II-beta (normalized c = 1, opening rows F, N, NJ of interior/README.md with
     [u:v] = [p:-e]), h = (t-x) q_4 lies in V, and q_* = t(t-1)(t-k)(t-x) lies in V (N(q_*) = N(Jq_*) = 0;
     F(q_*) = 0 identically) exactly on the stated (3,3) cubic, after removing factors of k x (k-1).
"""
import sympy as sp

t, k, x = sp.symbols('t k x')
S = sp.symbols('S1:8')


def H1():
    J4 = sp.Matrix(4, 4, lambda i, j: S[i+j]).det()
    J3 = sp.Matrix(3, 3, lambda i, j: S[i+j]).det()
    fl = sp.factor_list(sp.expand(J4))
    assert len(fl[1]) == 1 and fl[1][0][1] == 1
    P = sp.Poly(J4, S[6])
    assert P.degree() == 1 and sp.expand(P.coeff_monomial(S[6]) - J3) == 0
    print('[X] H1: J_4 irreducible over Q (factor_list: one factor, multiplicity 1); degree 1 in S_7 with coefficient J_3')


def moments_of(poly, row):
    """row = [r_1..r_6]; returns sum_j r_j * coeff(poly, t^j)."""
    P = sp.Poly(sp.expand(poly), t)
    assert P.coeff_monomial(1) == 0 and P.degree() <= len(row)
    return sp.expand(sum(row[j-1]*P.coeff_monomial(t**j) for j in range(1, P.degree() + 1)))


def H2():
    F = [k**j - k**3*(6*k**2 - 15*k + 10) for j in range(1, 7)]
    A = [sp.Integer(1)]; P = [sp.Integer(0)]
    for j in range(5):
        A.append(x*A[j]); P.append(sp.expand(x*P[j] + F[j]))
    q4 = t*(t - 1)*(t - sp.Rational(1, 2))*(t - k)
    J = lambda f: sp.integrate(f, (t, 0, t))
    e = moments_of(J(J(q4)), A); pp = moments_of(J(J(q4)), P)
    u, v = pp, -e
    N = [sp.expand(u*a + v*b) for a, b in zip(A, P)]
    NJ = lambda f: moments_of(J(f), N)
    h = (t - x)*q4
    assert moments_of(h, F[:5]) == 0 and moments_of(h, N) == 0 and sp.expand(NJ(h)) == 0
    qs = t*(t - 1)*(t - k)*(t - x)
    assert moments_of(qs, F[:5]) == 0
    a1, a2 = moments_of(qs, N), NJ(qs)
    g = sp.factor_list(sp.gcd(a1, a2))
    cubic = (18*k**3*(x - 1)**2 + k**2*(-12*x**3 - 15*x**2 + 65*x - 37)
             + k*(24*x**3 - 25*x**2 - 21*x + 20) - 12*x**3 + 23*x**2 - 10*x)
    keep = [(fa, m) for fa, m in g[1] if sp.Poly(fa, k, x).total_degree() > 0
            and sp.simplify(fa - k) != 0 and sp.simplify(fa - x) != 0 and sp.simplify(fa - (k - 1)) != 0]
    print('[X] H2: h = (t-x)q_4 in V; F(q_*) = 0; factors of gcd(N(q_*), N(Jq_*)):',
          [(sp.factor(fa), m) for fa, m in g[1]])
    assert len(keep) == 1 and sp.expand(sp.Poly(keep[0][0], k, x).monic().as_expr()
                                        - sp.Poly(cubic, k, x).monic().as_expr()) == 0
    print('[X] H2: after removing k, x, k-1 the gcd is exactly the (3,3) cubic of interior/README.md')


if __name__ == '__main__':
    print('sympy', sp.__version__)
    H1()
    H2()
    print('DONE')
