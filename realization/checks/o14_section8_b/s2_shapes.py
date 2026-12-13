"""Step 2: finite shape tests of README Sec. 8 (endpoint end), own derivation and code.

Each test returns the irreducible factors in b (integer, primitive) of a necessary univariate
condition, after removing factors that force F_5 = 0 and constants.  Usage:
  python s2_shapes.py TEST [TEST ...]    (TEST names below; 'all' runs the cheap ones)
Results are appended to shapes_<TEST>.txt (one factor per line) and printed.
"""
import sys, time, pickle
import sympy as S
import flint
from s8lib import b, t, c, y, Y, X, G, Fcoef, Fpoly, Jt
from flintutil import to_fl, to_sym, factors, vars_of

F5BAD = {1: [b - 9, b - 10, b - 11, b - 12], 2: [b - 10, b - 11, b - 12]}


def bfactors(expr_or_fl, m, label):
    """Irreducible b-factors of a nonzero univariate polynomial in b, F_5 factors removed."""
    P = expr_or_fl if isinstance(expr_or_fl, flint.fmpz_mpoly) else to_fl(expr_or_fl, ('b',))
    assert not P.is_zero(), label + ': identically zero'
    out = []
    for q, e in factors(P):
        qs = S.expand(to_sym(q))
        if S.Poly(qs, b).degree() <= 0:
            continue
        if any(S.rem(qs, bad, b) == 0 for bad in F5BAD[m]):
            continue
        out.append((qs, e))
    return out


def strip_t(p, var=t):
    """Divide by the largest power of var."""
    P = S.Poly(S.expand(p), var)
    low = min(mon[0] for mon in P.monoms())
    return S.expand(S.cancel(p / var**low))


def res(p, q, v, names):
    return to_fl(p, names).resultant(to_fl(q, names), v)


def ratio_test(H):
    """H has roots r and r/2 (r != 0, H(0) != 0): Res_t(H(t), H(2t))."""
    return res(H, H.subs(t, 2 * t), 't', ('t', 'b'))


def double_test(H):
    return res(H, S.diff(H, t), 't', ('t', 'b'))


def project_b(P):
    """fmpz_mpoly in ('t','b') free of t -> polynomial in ('b',)."""
    assert P.degrees()[0] == 0
    return to_fl(to_sym(P), ('b',))


def test_shapes(m):
    F = Fpoly(m)
    out = {}
    HF = strip_t(F)
    out['F double'] = bfactors(project_b(double_test(HF)), m, 'F double')
    out['F ratio'] = bfactors(project_b(ratio_test(HF)), m, 'F ratio')
    Hd = strip_t(S.diff(F, t))
    out["F' ratio"] = bfactors(project_b(ratio_test(Hd)), m, "F' ratio")
    out["F' double"] = bfactors(project_b(double_test(Hd)), m, "F' double")
    if m == 1:
        R = strip_t(t * S.diff(F, t) - F)
        out["tF'-F double"] = bfactors(project_b(double_test(R)), m, 'r double')
        out["tF'-F ratio"] = bfactors(project_b(ratio_test(R)), m, 'r ratio')
        Rd = strip_t(S.diff(t * S.diff(F, t) - F, t))
        out["(tF'-F)' ratio"] = bfactors(project_b(ratio_test(Rd)), m, 'r deriv ratio')
        base = res(strip_t(F), strip_t(Jt(F)), 't', ('t', 'b'))
        out['F,JF common root'] = bfactors(project_b(base), m, 'base')
    return out


def stage7(u, m_ord):
    """(u(c y) - y^3(6y^2-15y+10) u(c)) / (c^o y^o (y-1)), o = order of u at 0."""
    a = y**3 * (6 * y**2 - 15 * y + 10)
    num = S.expand(u.subs(t, c * y) - a * u.subs(t, c))
    q, r = S.div(S.Poly(num, y, c), S.Poly(c**m_ord * y**m_ord * (y - 1), y, c))
    assert r.is_zero
    return q.as_expr()


def two_root(m, shift):
    """II-beta with V = <F, v>, v = (t-shift) F': h in V vanishes at c, c/2; N_7 kills F and v."""
    F = Fpoly(m)
    v = S.expand((t - shift) * S.diff(F, t))
    ordv = m if shift == 0 else m - 1
    h2 = S.expand(F.subs(t, c / 2) * v.subs(t, c) - F.subs(t, c) * v.subs(t, c / 2))
    E1 = stage7(F, m)
    E2 = stage7(v, ordv)
    D = res(E1, E2, 'y', ('y', 'c', 'b'))
    assert not D.is_zero()
    names = ('c', 'b')
    Dc = to_fl(to_sym(D), names)
    H2 = to_fl(h2, names)
    cands = []
    lists = []
    for P in (H2, Dc):
        pb, pc = [], []
        for q, e in factors(P):
            vs = vars_of(q)
            if to_sym(q) in (c, -c):
                continue                                   # c != 0
            if 'c' not in vs:
                pb.append(q)
            else:
                pc.append(q)
        lists.append(pc)
        for q in pb:
            cands += bfactors(to_fl(to_sym(q), ('b',)), m, 'pure b')
    for u_ in lists[0]:
        for w in lists[1]:
            r = u_.resultant(w, 'c')
            if r.is_zero():
                raise RuntimeError('common factor in two-root elimination')
            cands += bfactors(to_fl(to_sym(r), ('b',)), m, 'two-root')
    return {'two-root shift %d' % shift: cands}


def alpha_I_F2():
    """m=1, genuine F2, I-alpha: (t-G)(6t^2-15ct+10c^2) prop. (tF-2JF)/t^3."""
    F = Fpoly(1)
    Q = S.Poly(S.expand(S.cancel((t * F - 2 * Jt(F)) / t**3)), t)
    assert Q.degree() == 3
    a3, a2, a1, a0 = Q.all_coeffs()
    s1, s2 = -a2 / a3, a1 / a3
    cond = S.expand(S.together(4 * (s1 - G)**2 - 15 * (s2 - G * (s1 - G))))
    cond = S.numer(S.together(cond))
    r = res(Q.as_expr().subs(t, G), cond, 'G', ('G', 'b'))
    return {'I-alpha F2': bfactors(project_b(r), 1, 'Ia F2')}


def beta_I_F2():
    """m=1, genuine F2, I-beta; README 'In I-beta, h = (t-X) t^2 (t-c)^2'."""
    F = Fpoly(1)
    JF = Jt(F)
    L = S.expand(JF.subs(t, c) * t * F - c * F.subs(t, c) * JF)
    Ld = S.expand(S.diff(L, t).subs(t, c))
    Ld = S.expand(S.cancel(Ld / c**(min(m_[0] for m_ in S.Poly(Ld, c).monoms()))))
    L2 = S.Poly(S.expand(S.cancel(L / t**2)), t)
    # quotient by (t-c)^2 after removing value and first Taylor term
    Lc = L2.as_expr().subs(t, c)
    Lpc = S.diff(L2.as_expr(), t).subs(t, c)
    num = S.Poly(S.expand(L2.as_expr() - Lc - Lpc * (t - c)), t)
    Qd, rem = S.div(num, S.Poly((t - c)**2, t))
    assert rem.is_zero and Qd.degree() == 2
    Fp_c = S.diff(F, t).subs(t, c)
    u = [None, S.Integer(1)]
    v = [None, S.Integer(0)]
    for j in range(1, 6):
        u.append(X * u[j])
        v.append(X * v[j] + j * c**(j - 1) - (Fp_c if j == 1 else 0))
    def act(seq, P):
        P = S.Poly(S.expand(P), t)
        return S.expand(sum(P.coeff_monomial(t**j) * seq[j] for j in range(1, 7)))
    q = t**2 * (t - c)**2
    J2q = Jt(Jt(q))
    polys = {'F': F, 'JF': JF, 'J2q': J2q}
    names = ('X', 'c', 'b')
    LdF = to_fl(Ld, ('c', 'b'))
    Wc = [w for w, e in factors(LdF) if 'c' in vars_of(w) and to_sym(w) not in (c, -c)]
    pureLd = [w for w, e in factors(LdF) if 'c' not in vars_of(w)]
    out = []
    for w in pureLd:
        out += bfactors(to_fl(to_sym(w), ('b',)), 1, 'Ib pure Ld')
    base = res(S.expand(S.cancel(F / t)), S.expand(S.cancel(JF / t**2)), 't', ('t', 'b'))
    out += bfactors(project_b(base), 1, 'Ib base')
    used = None
    for n1, n2 in (('F', 'JF'), ('F', 'J2q'), ('JF', 'J2q')):
        P1, P2 = polys[n1], polys[n2]
        M = S.expand(act(u, P1) * act(v, P2) - act(v, P1) * act(u, P2))
        r1 = to_fl(to_sym(res(M, Qd.as_expr().subs(t, X), 'X', names)), ('c', 'b'))
        shared = [w for w in Wc if any(q == w or q == -w for q, e in factors(r1))]
        print('  I-beta F2 minor', (n1, n2), 'shares the double-root curve factor:', bool(shared), flush=True)
        if shared:
            continue
        cand = []
        for qf, e in factors(r1):
            if to_sym(qf) in (c, -c):
                continue
            if 'c' not in vars_of(qf):
                cand += bfactors(to_fl(to_sym(qf), ('b',)), 1, 'Ib pure r1')
                continue
            for w in Wc:
                rr = qf.resultant(w, 'c')
                cand += bfactors(to_fl(to_sym(rr), ('b',)), 1, 'Ib')
        print('  I-beta F2 minor', (n1, n2), 'residual factor degrees', [S.degree(x, b) for x, e in cand], flush=True)
        if used is None:
            used = (n1, n2)
            out += cand
    return {'I-beta F2': out}


def alpha_II_F2():
    """m=1, genuine F2, II-alpha."""
    F = Fpoly(1)
    E = stage7(F, 1)
    Ec = S.diff(E, c)
    names3 = ('y', 'c', 'b')
    R0 = to_fl(to_sym(res(E, Ec, 'y', names3)), ('c', 'b'))
    assert not R0.is_zero()
    q = t * (t - c) * (t - c / 2) * (t - c * y)
    h = Jt(q)
    cols = [h, t * h, t * F, Jt(F)]
    mat = [[S.Poly(S.expand(p), t).coeff_monomial(t**d) for p in cols] for d in range(2, 7)]
    out = []
    norms = []
    for rows in ((0, 1, 2, 3), (0, 1, 2, 4)):
        mn = S.expand(S.Matrix([mat[i] for i in rows]).det())
        mnf = to_fl(mn, names3)
        keep = 1
        for fq, e in factors(mnf):
            if to_sym(fq) in (c, y, y - 1, -c, -y, 1 - y):
                continue
            keep *= fq**e
        r = to_fl(to_sym(keep.resultant(to_fl(E, names3), 'y')), ('c', 'b'))
        rf = 1
        for fq, e in factors(r):
            if to_sym(fq) in (c, -c):
                continue
            rf *= fq**e
        n = rf.resultant(R0, 'c')
        norms.append(to_fl(to_sym(n), ('b',)))
    g = norms[0].gcd(norms[1])
    assert not norms[0].is_zero() and not norms[1].is_zero()
    return {'II-alpha F2 (gcd of two norms)': bfactors(g, 1, 'IIa F2')}


def beta_II_quartic():
    """m=1, genuine F2, II-beta, F(c) = 0: roots c,Y,X of F/t, det of the two functionals."""
    F = Fpoly(1)
    F1 = S.expand(S.cancel(F / t))
    F1c, F1Y, F1X = F1.subs(t, c), F1.subs(t, Y), F1.subs(t, X)
    F2cY = S.expand(S.cancel((F1Y - F1c) / (Y - c)))
    F2cX = F2cY.subs(Y, X)
    F3 = S.expand(S.cancel((F2cX - F2cY) / (X - Y)))
    a5 = Y**3 * (6 * Y**2 - 15 * Y * c + 10 * c**2)      # c^5 a
    q = t * (t - c) * (t - c / 2) * (t - Y)
    v = Jt(Jt(q))
    JF = Jt(F)
    def evX(u):
        return u.subs(t, X)
    def H2(u):
        return (c - X) * c**5 * u.subs(t, Y) - a5 * (Y - X) * u.subs(t, c)
    Det = S.expand(evX(JF) * H2(v) - evX(v) * H2(JF))
    names = ('X', 'Y', 'c', 'b')
    Df = to_fl(Det, names)
    keep = 1
    removed = []
    for fq, e in factors(Df):
        s_ = to_sym(fq)
        if s_ in (c, Y, X, X - Y, Y - X, X - c, c - X, Y - c, c - Y, -c, -Y, -X):
            removed.append((s_, e))
            continue
        keep *= fq**e
    print('  quartic: removed root-difference factors', removed, flush=True)
    r1 = keep.resultant(to_fl(F3, names), 'X')
    r2 = r1.resultant(to_fl(F2cY, names), 'Y')
    r3 = r2.resultant(to_fl(F1c, names), 'c')
    r3 = to_fl(to_sym(r3), ('b',))
    return {'II-beta F2 quartic': bfactors(r3, 1, 'IIb quartic')}


TESTS = {
    'shapes1': lambda: test_shapes(1),
    'shapes2': lambda: test_shapes(2),
    'tworoot1': lambda: two_root(1, 0),
    'tworoot2': lambda: two_root(2, 0),
    'tworoot2s': lambda: two_root(2, 1),
    'alphaI': alpha_I_F2,
    'betaI': beta_I_F2,
    'alphaII': alpha_II_F2,
    'quartic': beta_II_quartic,
}

if __name__ == '__main__':
    names = sys.argv[1:]
    if names == ['all']:
        names = ['shapes1', 'shapes2', 'tworoot1', 'tworoot2', 'tworoot2s', 'alphaI']
    for nm in names:
        t0 = time.time()
        res_ = TESTS[nm]()
        for key, fl in res_.items():
            print(nm, '|', key, '| degrees', [S.degree(q, b) for q, e in fl], flush=True)
            for q, e in fl:
                print('   ', e, q, flush=True)
        with open('shapes_%s.pkl' % nm, 'wb') as fh:
            pickle.dump({kk: [(str(q), e) for q, e in v] for kk, v in res_.items()}, fh)
        print(nm, 'time %.1f s' % (time.time() - t0), flush=True)
