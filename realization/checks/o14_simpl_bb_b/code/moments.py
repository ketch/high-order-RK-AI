"""Physical-moment linear forms, derived from the definitions only (check B, own code).

Definitions used (bb/README.md, "Moments of the scalar identity"):
  B(g, h) = int_0^1 g h dt, J = integration from 0, t' = 1 - t,
  f = sum_{i=1}^6 f_i t^i  (Jf has a double zero at 0),
  m_j(f) = B(Jf, t'^j) for 0 <= j <= 6, theta = m_0,
  kappa = 1/56, f_1 = f'(0).
Returns the coefficient vectors (over j = 1..6) of theta, Jf(1) and kappa*f_1 in the
physical moments m_1..m_6.
"""
import sympy as sp

t = sp.symbols('t')
KAPPA = sp.Rational(1, 56)


def moment_forms():
    fs = sp.symbols('f1:7')
    f = sum(fs[i - 1] * t**i for i in range(1, 7))
    Jf = sp.integrate(f, (t, 0, t))
    m = [sp.integrate(sp.expand(Jf * (1 - t)**j), (t, 0, 1)) for j in range(0, 7)]
    Mmat = sp.Matrix([[sp.diff(m[j], fs[i]) for i in range(6)] for j in range(1, 7)])
    # check the stated matrix i! j! / (i+j+2)!
    for j in range(1, 7):
        for i in range(1, 7):
            assert Mmat[j - 1, i - 1] == sp.factorial(i) * sp.factorial(j) / sp.factorial(i + j + 2)
    Minv = Mmat.inv()
    theta_row = sp.Matrix([[sp.diff(m[0], fs[i]) for i in range(6)]]) * Minv
    Jf1_row = sp.Matrix([[sp.diff(Jf.subs(t, 1), fs[i]) for i in range(6)]]) * Minv
    f1_row = sp.Matrix([[1 if i == 0 else 0 for i in range(6)]]) * Minv
    return ([sp.nsimplify(x) for x in theta_row], [sp.nsimplify(x) for x in Jf1_row],
            [KAPPA * x for x in f1_row])


def check_moment_identity():
    """m_j(D_z f) = j(1-z) m_{j-1} - (j+2) m_j (j >= 1) and the j = 0 endpoint form,
    with D_z v = (t - z) v' + z v'(0) K', K'(0) = K(1) = 1, K(0) = 0, B(K, 1) = kappa,
    B(K, t'^j) = 0 for 1 <= j <= 6.  K is realized as a degree-8 polynomial."""
    z = sp.symbols('z')
    fs = sp.symbols('f1:7')
    f = sum(fs[i - 1] * t**i for i in range(1, 7))
    ks = sp.symbols('k1:9')
    K = sum(ks[i - 1] * t**i for i in range(1, 9))
    eqs = [sp.diff(K, t).subs(t, 0) - 1, K.subs(t, 1) - 1,
           sp.integrate(K, (t, 0, 1)) - KAPPA]
    eqs += [sp.integrate(sp.expand(K * (1 - t)**j), (t, 0, 1)) for j in range(1, 7)]
    sol = sp.solve(eqs, ks, dict=True)
    assert len(sol) == 1
    K = K.subs(sol[0])
    Dzf = (t - z) * sp.diff(f, t) + z * sp.diff(f, t).subs(t, 0) * sp.diff(K, t)

    def mom(g, j):
        return sp.integrate(sp.expand(sp.integrate(g, (t, 0, t)) * (1 - t)**j), (t, 0, 1))
    for j in range(1, 7):
        assert sp.expand(mom(Dzf, j) - (j * (1 - z) * mom(f, j - 1) - (j + 2) * mom(f, j))) == 0
    Jf1 = sp.integrate(f, (t, 0, 1))
    assert sp.expand(mom(Dzf, 0) - ((1 - z) * Jf1 - 2 * mom(f, 0) + z * KAPPA * fs[0])) == 0
    return True


if __name__ == '__main__':
    th, jf, kf = moment_forms()
    print('theta coefficients in m_1..m_6:', th)
    print('Jf(1) coefficients:', jf)
    print('kappa*f_1 coefficients:', kf)
    A = [54, -675, 3300, -7425, 7722, -3003]
    assert th == A, th
    assert kf == [-j * A[j - 1] for j in range(1, 7)], 'B_j = -j A_j fails'
    print('theta coefficients equal (54,-675,3300,-7425,7722,-3003): yes')
    print('kappa f_1 coefficients equal -j A_j (round-9 B vector): yes')
    print('moment identity for D_z (j=0..6):', check_moment_identity())
