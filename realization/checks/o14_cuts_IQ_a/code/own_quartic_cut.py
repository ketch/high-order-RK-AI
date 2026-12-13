"""Own check of the common-quartic cut Q (round3.md, "A four-by-four quartic test").

Written from the statements, not from ChatGPT's code.  Notation:
  f = sum_{i=1}^5 f_i t^i (left quintic), F(x) = f(x)/x = a_0 + ... + a_4 x^4, a_i = f_{i+1};
  S_j (j = 1..7) the moments of the stage-eleven functional, S(t^j) = S_j;
  m_i = S_{i+3}/((i+2)(i+3)) = S(J^2 t^{i+1}), i = 0..4  (J = integration from 0);
  L(G) = sum_{j=1}^4 S(J^2 t^j) sum_{i=j+1}^5 f_i G^{i-j-1}  (end_checks/README.md, common-quartic test);
  M = the 4x4 matrix of round3.md with b, d as defined there;  Q = det M.
Checks:
  Q1 [X] Res_{4,3}(F, L) = a_4^5 det M after substituting m_4 = -(sum_{i<4} a_i m_i)/a_4
      (i.e. on S(J^2 f) = 0), as an identity in Q(a)[m]; Res computed from an own Sylvester matrix.
  Q2 [X] L(G) = S(J^2 q_G) - (S_2/2) F(G), where q_G = synthetic quotient of f by (t - G):
      so at a root z of F, L(z) = S(J^2 (f/(t-z))).
  Q3 [X] sum a_i m_i = S(J^2 f), and with S_j = B(t^j, (t'-(1-w)) g):  S(p) = -B((t-w)p, g), so
      S(J^2 f) = -(B(tJ^2 f, g) - w B(J^2 f, g)) (two of the eight central forms).
  Q4 [X] positive control: random rational common-quartic f = (t-z) q (q in t P_3, f_1 f_5 != 0) and a
      random functional S with S(J^2 f) = S(J^2 q) = 0: det M = 0; negative control: S(J^2 q) != 0
      gives det M != 0.
"""
import random
import sympy as sp
from fractions import Fraction as Fr

G, t, w = sp.symbols('G t w')
a = sp.symbols('a0:5')
m = sp.symbols('m0:5')
Ssym = sp.symbols('S1:8')


def Mmatrix(a, m):
    b = -sum(a[i]*m[i+1] for i in range(4))
    d = -a[4]*sum(a[i]*m[i+2] for i in range(3)) - a[3]*b
    return sp.Matrix([[m[0], m[1], m[2], a[4]*m[3]],
                      [m[1], m[2], m[3], a[4]*m[4]],
                      [m[2], m[3], m[4], b],
                      [a[4]*m[3], a[4]*m[4], b, d]])


def sylvester(p, q, dp, dq, x):
    """Sylvester matrix at prescribed degrees dp, dq (leading coefficient may vanish)."""
    P = sp.Poly(p, x); Q = sp.Poly(q, x)
    cp = [P.coeff_monomial(x**k) for k in range(dp, -1, -1)]
    cq = [Q.coeff_monomial(x**k) for k in range(dq, -1, -1)]
    n = dp + dq
    rows = []
    for s in range(dq):
        rows.append([0]*s + cp + [0]*(n - dp - 1 - s))
    for s in range(dp):
        rows.append([0]*s + cq + [0]*(n - dq - 1 - s))
    return sp.Matrix(rows)


def L_of(fco, S, x):
    # fco[i] = f_i for i = 1..5 (fco[0] unused); S[j] = S_j for j = 1..7 (S[0] unused)
    return sum(S[j+2]*sp.Rational(1, (j+1)*(j+2)) * sum(fco[i]*x**(i-j-1) for i in range(j+1, 6))
               for j in range(1, 5))


def check_Q1():
    fco = [0] + list(a)                  # f_i = a_{i-1}
    # m_i = S_{i+3}/((i+2)(i+3)); write S in terms of m for i = 0..3 (S_3..S_6)
    S = [0, Ssym[0], Ssym[1]] + [m[i]*(i+2)*(i+3) for i in range(4)] + [m[4]*42]
    Fx = sum(a[i]*G**i for i in range(5))
    Lx = sp.expand(L_of(fco, S, G))
    # L has degree 3 in G with leading coefficient a_4 m_0
    assert sp.Poly(Lx, G).degree() == 3 and sp.expand(sp.Poly(Lx, G).LC() - a[4]*m[0]) == 0
    res = sylvester(Fx, Lx, 4, 3, G).det(method='berkowitz')
    m4 = -sum(a[i]*m[i] for i in range(4))/a[4]
    detM = Mmatrix(a, list(m[:4]) + [m4]).det(method='berkowitz')
    diff = sp.simplify(sp.together(sp.expand(res) - a[4]**5*detM))
    assert diff == 0, diff
    # also: det M is a polynomial with each term of degree 2 in a and 4 in m (before substitution)
    D = sp.Poly(sp.expand(Mmatrix(a, m).det(method='berkowitz')), *a, *m)
    degs = {(sum(e[:5]), sum(e[5:])) for e in D.monoms()}
    print('[X] Q1: Res_{4,3}(F,L) = a_4^5 det M on S(J^2 f)=0, exact in Q(a)[m]; '
          'bidegrees (a,m) of the terms of det M:', sorted(degs))


def check_Q2():
    f = sp.symbols('f1:6')
    fco = [0] + list(f)
    fpoly = sum(f[i-1]*t**i for i in range(1, 6))
    q, r = sp.div(sp.Poly(fpoly, t), sp.Poly(t - G, t))
    # r = f(G), q = synthetic quotient; q(0) = F(G) = f(G)/G as polynomials
    F_G = sum(f[i-1]*G**(i-1) for i in range(1, 6))
    assert sp.expand(q.as_expr().subs(t, 0) - F_G) == 0
    Sfun = lambda p: sum(sp.Poly(p, t).coeff_monomial(t**j)*Ssym[j-1] for j in range(1, 8))
    J2 = lambda p: sp.integrate(sp.integrate(p, (t, 0, t)), (t, 0, t))
    lhs = sp.expand(L_of(fco, [0] + list(Ssym), G))
    rhs = sp.expand(Sfun(sp.expand(J2(q.as_expr()))) - Ssym[1]/2*F_G)
    assert sp.expand(lhs - rhs) == 0
    print('[X] Q2: L(G) = S(J^2 q_G) - (S_2/2) F(G), q_G the synthetic quotient of f by t-G')


def Bpair(p, g):
    """B(p, g) = int_0^1 p(t) g(1-t) dt, g given as a polynomial in t' (here in the symbol t)."""
    return sp.integrate(sp.expand(p*g.subs(t, 1 - t)), (t, 0, 1))


def check_Q3():
    f = sp.symbols('f1:6'); gs = sp.symbols('g1:6')
    fpoly = sum(f[i-1]*t**i for i in range(1, 6)); gpoly = sum(gs[i-1]*t**i for i in range(1, 6))
    sh = sp.expand((t - (1 - w))*gpoly)        # (t' - (1-w)) g written in the variable t'
    S = [0] + [Bpair(t**j, sh) for j in range(1, 8)]
    m_ = [S[i+3]/((i+2)*(i+3)) for i in range(5)]
    lhs = sp.expand(sum(f[i]*m_[i] for i in range(5)))
    J2f = sp.integrate(sp.integrate(fpoly, (t, 0, t)), (t, 0, t))
    rhs = sp.expand(-(Bpair(t*J2f, gpoly) - w*Bpair(J2f, gpoly)))
    assert sp.expand(lhs - rhs) == 0
    # and S(p) = -B((t-w)p, g) for every monomial p = t^j
    for j in range(1, 8):
        assert sp.expand(S[j] + Bpair((t - w)*t**j, gpoly)) == 0
    print('[X] Q3: sum a_i m_i = S(J^2 f) = -(B(tJ^2f,g) - w B(J^2f,g)) with S_j = B(t^j,(t\'-(1-w))g)')


def check_Q4(trials=5, seed=20261213):
    rng = random.Random(seed)
    J2 = lambda p: sp.integrate(sp.integrate(p, (t, 0, t)), (t, 0, t))
    for k in range(trials):
        while True:
            cub = [sp.Rational(rng.randint(-9, 9), rng.randint(1, 5)) for _ in range(4)]
            z = sp.Rational(rng.randint(-9, 9), rng.randint(1, 5))
            if k == trials - 1:
                z = cub[0]  # a repeated root control: z = a root of q? set q to have root z below
            q = sp.expand(t*sum(c*t**i for i, c in enumerate(cub)))
            if k == trials - 1:
                q = sp.expand(t*(t - z)*(t**2 + cub[1]*t + cub[2]))
            fpoly = sp.expand((t - z)*q)
            fc = [sp.Poly(fpoly, t).coeff_monomial(t**i) for i in range(6)]
            if fc[1] != 0 and fc[5] != 0 and z != 0:
                break
        # random S with S(J^2 f) = S(J^2 q) = 0: solve two linear conditions for S_6, S_7
        Sv = list(sp.symbols('s1:8'))
        Sfun = lambda p: sum(sp.Poly(p, t).coeff_monomial(t**j)*Sv[j-1] for j in range(1, 8))
        e1, e2 = Sfun(sp.expand(J2(fpoly))), Sfun(sp.expand(J2(q)))
        vals = {Sv[j]: sp.Rational(rng.randint(-20, 20), rng.randint(1, 7)) for j in range(5)}
        sol = sp.solve([e1.subs(vals), e2.subs(vals)], [Sv[5], Sv[6]], dict=True)
        assert len(sol) == 1
        vals.update(sol[0])
        S = [0] + [vals[s] for s in Sv]
        aa = fc[1:6]
        mm = [S[i+3]/((i+2)*(i+3)) for i in range(5)]
        assert sum(x*y for x, y in zip(aa, mm)) == 0
        Qv = Mmatrix(aa, mm).det()
        # negative control: drop the tail condition (perturb S_5, re-solve S_7 from S(J^2 f) = 0 only)
        vals2 = dict(vals); vals2[Sv[4]] += 1
        sol2 = sp.solve([e1.subs({k_: v for k_, v in vals2.items() if k_ != Sv[6]})],
                        [Sv[6]], dict=True)
        vals2.update(sol2[0])
        S2 = [0] + [vals2[s] for s in Sv]
        mm2 = [S2[i+3]/((i+2)*(i+3)) for i in range(5)]
        assert sum(x*y for x, y in zip(aa, mm2)) == 0
        tail2 = Sfun(sp.expand(J2(q))).subs(vals2)
        Qv2 = Mmatrix(aa, mm2).det()
        print('[X] Q4 trial', k, 'z =', z, 'det M =', Qv, '| negative control: S(J^2 q) =', tail2,
              ', det M =', Qv2 if Qv2 == 0 else 'nonzero')
        assert Qv == 0 and tail2 != 0 and Qv2 != 0


if __name__ == '__main__':
    print('sympy', sp.__version__)
    check_Q2()
    check_Q3()
    check_Q1()
    check_Q4()
    print('ALL Q CHECKS PASSED')
