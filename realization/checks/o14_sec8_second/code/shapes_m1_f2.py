"""m = 1, genuine F2 at the endpoint end: the four rows of tab:shapes (I-alpha, I-beta, II-alpha,
II-beta with fbar(xi) = 0) and the polynomial P_21 (sec4_aa_ranks.tex, proof of
prop:endpointcases).  Own code, built from the note's definitions.

Usage: python shapes_m1_f2.py [Ia|Ib|IIa|IIb0|P21|all]

Conventions: units of lambda; fbar_1 = 1; xi, zeta, X, G opening nodes / F2 node (nonzero).
Only factors that are nonzero at every admissible point are removed before a resultant
(xi, zeta, zeta - xi, and for ordered roots the root differences); the final polynomial in beta is
factored completely and all its factors are reported.  Factors forcing fbar_5 = 0
(beta in {9,10,11,12}) are marked.
"""
import sys, time
import sympy as sp
from common import fbar, Upsilon
from flintutil import to_fl, strip, CTX, GENS, b, x, z, X, r

t = sp.Symbol('t')
T0 = time.time()
def log(*a):
    print(*a, flush=True)

fb = fbar(1, b)                                 # fbar_1 = 1
FB = sum(fb[i] * t ** i for i in range(1, 6))  # fbar(t)
JFB = sp.integrate(FB, (t, 0, t))
def ev(p, val):
    return sp.expand(p.subs(t, val))
def J(p):
    return sp.integrate(sp.expand(p), (t, 0, t))
Gb, Gx, Gz, GX, Gr = (GENS[n] for n in ('b', 'x', 'z', 'X', 'r'))
F5BAD = [Gb - 9, Gb - 10, Gb - 11, Gb - 12]

RESULTS = {}
def report(P, label):
    c, fac = P.factor()
    RESULTS[label] = [(str(g), e) for g, e in fac]
    out = []
    for g, e in fac:
        d = g.degrees()
        assert d[1:] == (0, 0, 0, 0), 'not a polynomial in beta only'
        tag = ' (fbar_5 = 0)' if any(g == q for q in F5BAD) else ''
        out.append((d[0], e, str(g) if d[0] <= 3 else 'deg %d' % d[0], tag))
    out.sort()
    log('RESULT %s: factors (degree, multiplicity, factor):' % label)
    for o in out:
        log('   ', o)
    return fac


def run_Ia():
    log('== F2, I-alpha ==')
    C = sp.expand(sp.cancel((t * FB - 2 * JFB) / t ** 3))
    assert sp.Poly(C, t).degree() == 3
    log('cubic C(t) = (t fbar - 2 J fbar)/t^3, leading coeff', sp.factor(sp.Poly(C, t).LC()))
    # two roots t1, t2 = r t1 with 4(t1+t2)^2 = 15 t1 t2  <=>  4 r^2 - 7 r + 4 = 0
    Ct = to_fl(C.subs(t, z))                  # C(zeta)
    Crt = to_fl(C.subs(t, r * z))             # C(r zeta)
    R1 = Ct.resultant(Crt, 'z')
    R1 = strip(R1, [Gr, Gr - 1, Gr + 1], log, 'Res_t(C(t),C(rt))')   # r = 0, +-1 are not roots of 4r^2-7r+4
    N = to_fl(4 * r ** 2 - 7 * r + 4).resultant(R1, 'r')
    return report(N, 'F2 I-alpha')


def run_Ib():
    log('== F2, I-beta ==')
    # L_xi = J fbar(xi) t fbar - xi fbar(xi) J fbar ; M = L/t^2 ; M'(xi) = 0 ; Q = M div (t-xi)^2
    L = sp.expand(ev(JFB, x) * t * FB - x * ev(FB, x) * JFB)
    M = sp.expand(sp.cancel(L / t ** 2))
    assert ev(M, x) == 0 or sp.expand(ev(M, x)) == 0
    dM = sp.expand(sp.diff(M, t).subs(t, x))
    Q, R = sp.div(sp.Poly(M, t), sp.Poly((t - x) ** 2, t))
    log('remainder of M mod (t-xi)^2 equals dM(xi)*(t-xi):', sp.expand(R.as_expr() - dM * (t - x)) == 0)
    Qx = sp.expand(Q.as_expr().subs(t, X))           # quadratic in X, roots X and G
    # stage-nine moments: n = a*s1 + rho*s2, s1_i = X^(i-1), s2_1 = 0, s2_{i+1} = X s2_i + N7(t^i),
    # N7(p) = p'(xi) - fbar'(xi) p'(0)   (fbar_1 = 1)
    dfx = sp.expand(sp.diff(FB, t).subs(t, x))
    N7 = {i: i * x ** (i - 1) - (dfx if i == 1 else 0) for i in range(1, 6)}
    s1 = {i: X ** (i - 1) for i in range(1, 7)}
    s2 = {1: sp.Integer(0)}
    for i in range(1, 6):
        s2[i + 1] = sp.expand(X * s2[i] + N7[i])
    def apply(s, p):
        P = sp.Poly(sp.expand(p), t)
        return sp.expand(sum(c * s[mono[0]] for mono, c in P.terms()))
    q = t ** 2 * (t - x) ** 2
    J2q = J(J(q))
    Y = sp.expand(apply(s1, FB) * apply(s2, J2q) - apply(s1, J2q) * apply(s2, FB))
    # sanity: N9 built from s1,s2 satisfies N9((t-X)t^i) = rho N7(t^i)
    for i in range(1, 6):
        assert sp.expand(apply(s2, (t - X) * t ** i) - N7[i]) == 0 and sp.expand(apply(s1, (t - X) * t ** i)) == 0
    nz = [Gx]
    Yf = strip(to_fl(Y), nz, log, 'Y')
    Qf = strip(to_fl(Qx), nz, log, 'Q(X)')
    dMf = strip(to_fl(dM), nz, log, "M'(xi)")
    A = Qf.resultant(Yf, 'X')
    A = strip(A, nz, log, 'Res_X(Q,Y)')
    N = dMf.resultant(A, 'x')
    return report(N, 'F2 I-beta')


def E_poly(p):
    """(xi^5 p(zeta) - zeta^3 (6 zeta^2 - 15 zeta xi + 10 xi^2) p(xi)) / (zeta xi (zeta - xi)) for p(0)=0"""
    num = sp.expand(x ** 5 * ev(p, z) - z ** 3 * (6 * z ** 2 - 15 * z * x + 10 * x ** 2) * ev(p, x))
    E = sp.cancel(num / (z * x * (z - x)))
    assert sp.fraction(sp.together(E))[1].free_symbols == set()
    return sp.expand(E)


def run_IIa():
    log('== F2, II-alpha ==')
    E = E_poly(FB)                                            # N7(fbar) = 0
    dF = sp.diff(FB, t)
    th = sp.expand(z * ev(dF, z) * x ** 4 - z ** 3 * (6 * z ** 2 - 15 * z * x + 10 * x ** 2) * ev(dF, x))  # x^4 * thetaN7(fbar)
    q = t * (t - x) * (t - x / 2) * (t - z)
    h = J(q)
    cols = [h, sp.expand(t * h), sp.expand(t * FB), JFB]
    Mat = sp.Matrix([[sp.Poly(c, t).coeff_monomial(t ** d) for c in cols] for d in range(1, 7)])
    log('coefficient rows of degree 1 (must vanish):', list(Mat.row(0)))
    m1 = sp.expand(Mat.extract([1, 2, 3, 4], [0, 1, 2, 3]).det())   # degrees 2,3,4,5
    m2 = sp.expand(Mat.extract([1, 2, 3, 5], [0, 1, 2, 3]).det())   # degrees 2,3,4,6
    nz = [Gx, Gz, Gz - Gx]
    Ef = strip(to_fl(E), nz, log, 'E')
    thf = strip(to_fl(th), nz, log, 'theta')
    m1f = strip(to_fl(m1), nz, log, 'minor 2345')
    m2f = strip(to_fl(m2), nz, log, 'minor 2346')
    A = strip(Ef.resultant(thf, 'z'), nz, log, 'Res_z(E,theta)')
    log('  degrees A', A.degrees(), 't=%.0f' % (time.time() - T0))
    B1 = strip(Ef.resultant(m1f, 'z'), nz, log, 'Res_z(E,m1)')
    B2 = strip(Ef.resultant(m2f, 'z'), nz, log, 'Res_z(E,m2)')
    log('  degrees B1 B2', B1.degrees(), B2.degrees(), 't=%.0f' % (time.time() - T0))
    N1 = A.resultant(B1, 'x')
    log('  N1 done, degree', N1.degrees(), 't=%.0f' % (time.time() - T0))
    report(N1, 'F2 II-alpha (minor 2345)')
    N2 = A.resultant(B2, 'x')
    log('  N2 done, degree', N2.degrees(), 't=%.0f' % (time.time() - T0))
    report(N2, 'F2 II-alpha (minor 2346)')
    return report(N1.gcd(N2), 'F2 II-alpha gcd')


def run_IIb0():
    log('== F2, II-beta with fbar(xi) = 0 ==')
    # xi, zeta, X, G distinct nonzero roots of fbar/t: U = xi, V = zeta, W = X
    U, V, W = x, z, X
    rr = sp.expand(sp.cancel(FB / t))
    rU = rr.subs(t, U)
    r2 = sp.expand(sp.cancel((rr.subs(t, V) - rr.subs(t, U)) / (V - U)))
    r3 = sp.expand(sp.cancel((r2.subs(V, W) - r2) / (W - V)))
    q = t * (t - U) * (t - U / 2) * (t - V)
    J2q = J(J(q))
    def phi1(p):
        return ev(p, W)
    def phi2(p):   # times U^5 (Upsilon(V/U) = V^3 (6V^2 - 15 V U + 10 U^2)/U^5)
        return sp.expand((U - W) * U ** 5 * ev(p, V) - V ** 3 * (6 * V ** 2 - 15 * V * U + 10 * U ** 2) * (V - W) * ev(p, U))
    # sanity: phi2((t-W) p) = (U-W)(V-W) U^5 N7(p)
    for i in range(1, 6):
        lhs = phi2((t - W) * t ** i)
        rhs = (U - W) * (V - W) * (U ** 5 * V ** i - V ** 3 * (6 * V ** 2 - 15 * V * U + 10 * U ** 2) * U ** i)
        assert sp.expand(lhs - rhs) == 0
    Y = sp.expand(phi1(JFB) * phi2(J2q) - phi1(J2q) * phi2(JFB))
    nz = [Gx, Gz, GX, Gz - Gx, GX - Gx, GX - Gz]
    Yf = strip(to_fl(Y), nz, log, 'Y')
    r3f = to_fl(r3); r2f = to_fl(r2); rf = to_fl(rU)
    A = strip(r3f.resultant(Yf, 'X'), nz, log, 'Res_W')
    B = strip(r2f.resultant(A, 'z'), nz, log, 'Res_V')
    N = rf.resultant(B, 'x')
    return report(N, 'F2 II-beta, fbar(xi) = 0')


def run_P21():
    log('== P_21 ==')
    r1 = [ev(FB, x), x * ev(FB, x), ev(JFB, x)]
    r2 = [ev(FB, x / 2), x / 2 * ev(FB, x / 2), ev(JFB, x / 2)]
    c = sp.Matrix(r1).cross(sp.Matrix(r2))
    P = sp.expand(c[0] * FB + c[1] * t * FB + c[2] * JFB)
    Dq, Dr = sp.div(sp.Poly(P, t), sp.Poly(t * (t - x) * (t - x / 2), t))
    assert Dr.is_zero
    D = Dq.as_expr()
    cont = sp.factor(sp.gcd_list(sp.Poly(sp.expand(D), t).coeffs()))
    log('content of the cubic:', cont)
    D = sp.expand(sp.cancel(D / cont))
    log('D(t) has t-degree', sp.Poly(D, t).degree(), '; t^3 coefficient', sp.factor(sp.Poly(D, t).LC()))
    E = E_poly(FB)
    Df = to_fl(D.subs(t, z))
    Ef = to_fl(E)
    R = Df.resultant(Ef, 'z')
    cR, fac = R.factor()
    log('Res_zeta(D, E) = %s *' % cR)
    for g, e in fac:
        log('   factor degrees (beta, xi):', g.degrees()[:2], 'mult', e, ('' if g.total_degree() > 8 else str(g)))
    fbx = to_fl(sp.expand(sp.cancel(ev(FB, x) / x)))
    for g, e in fac:
        if g.degrees()[:2] == (21, 21):
            P21 = g
            log('P21: degrees', g.degrees(), 'total degree', g.total_degree(), 'terms', len(list(g.terms())))
            open('P21.txt', 'w').write(str(g))
    for g, e in fac:
        if g == fbx or g == -fbx or g.degrees()[:2] == (4, 4):
            log('quartic factor equals fbar(xi)/xi up to sign:', g == fbx or g == -fbx, 'multiplicity', e)
    return fac


if __name__ == '__main__':
    which = sys.argv[1] if len(sys.argv) > 1 else 'all'
    for name, fn in [('Ia', run_Ia), ('Ib', run_Ib), ('IIb0', run_IIb0), ('P21', run_P21), ('IIa', run_IIa)]:
        if which in (name, 'all'):
            fn()
            log('time so far %.1f s' % (time.time() - T0))
    import json
    json.dump(RESULTS, open('factors_m1_f2_%s.json' % which, 'w'), indent=1)
