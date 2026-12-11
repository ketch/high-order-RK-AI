"""Independent generator of the (7,6) RKN systems of realization/rkn/NOTES.md Section 3.9 (and of positive controls).

Written from scratch for realization/rkn/order7/ (does not import rkn_trees.py or gen_ms.py).

Conditions of linear problems y'' = M(t) y, written with words w in the letters A (= abar, degree 2) and C (degree 1):
    d w 1 = int_0^1 Q_w            for deg w <= p-1,
    b w 1 = int_0^1 (1-t) Q_w      for deg w <= p-2,
where Q_w = w(J^2, t) 1, J = integration from 0 (A -> J^2, C -> multiplication by t), applied right to left.
Unknowns: a{i}_{j} (i > j), c{i}, d{i}, b{i}.

Options (comma-separated):
  bhat0      b_i := d_i (1 - c_i)
  dropb      (with bhat0) omit the b-conditions; each is the difference of the d-conditions of w and Cw, so the
             ideal does not change
  rho0       2 (d A)_j - d_j (1 - c_j)^2 = 0, j = 1..n
  R<i><j>    c_j := c_i                                   (repeated node)
  c<k>=<q>   c_k := q (q an integer or a fraction like 1/4)
  FF         (c_k - c_1) nu0_k = 0,  nu1_k - (c_1/3) nu0_k = 0           (branch "neither", columns)
  TF         nu0_k = 0,  (c_k - c_2) nu1_k = 0,  nu2_k - (c_2/2) nu1_k = 0   (branch "START only", columns)
  ROWS       (c_j - c_n) rho0_j = 0,  (1 - c_n)^2 rho1_j - 2 p_1(c_n) rho0_j = 0   (rows; both branches)
  EROW<i>    (c_k - c_i) rho1_k = 0                     (rows, branch END only, repeated pair in the class of c_i)
  EROW2      rho2_j rho1_k - rho2_k rho1_j = 0          (rows, branch END only: rho_2 in span{rho_1})
  XE6, XROWE, XCOLV, XCOLU, XROW0, XE1: consequences of the dimension counts with auxiliary unknowns
             (see the code and NOTES.md Section 2(d))
with nu_m = A c^m - c^(m+2)/((m+1)(m+2)), rho0 = d A - d (I-C)^2/2, rho1 = d C A - d p_1(C),
p_1(x) = ((1-x) - (1-x^3)/3)/2 = (J*)^2 x.

Usage:
  python3 gen7.py p n OPTIONS FORMAT out [prime]
     FORMAT: ms (msolve; prime required, 0 = rationals with integer coefficients) or sing (Singular, over QQ)
  python3 gen7.py polys p n OPTIONS        (print the polynomials, for checks)
"""
import sys
import math
from fractions import Fraction
import sympy as sp


def words_upto(deg):
    """All words (tuples of 'A', 'C') of degree <= deg, deg A = 2, deg C = 1."""
    W = {0: [()]}
    for k in range(1, deg + 1):
        W[k] = [('C',) + w for w in W[k - 1]] + ([('A',) + w for w in W[k - 2]] if k >= 2 else [])
    return [w for k in range(deg + 1) for w in W[k]]


def degw(w):
    return sum(2 if x == 'A' else 1 for x in w)


def Qpoly(w):
    """Q_w as a dict {power: Fraction}."""
    q = {0: Fraction(1)}
    for x in reversed(w):
        if x == 'C':
            q = {k + 1: v for k, v in q.items()}
        else:  # J^2 t^k = t^(k+2)/((k+1)(k+2))
            q = {k + 2: v / ((k + 1) * (k + 2)) for k, v in q.items()}
    return q


def integ(q, weight_one_minus_t=False):
    s = Fraction(0)
    for k, v in q.items():
        s += v / (k + 1)
        if weight_one_minus_t:
            s -= v / (k + 2)
    return s


def monic_legendre(k, t):
    """Monic polynomial of degree k orthogonal to P_(k-1) on [0,1] (shifted Legendre), by Gram-Schmidt over Q."""
    basis = []
    for m in range(k + 1):
        q = t ** m
        for b in basis:
            q -= sp.integrate(q * b, (t, 0, 1)) / sp.integrate(b * b, (t, 0, 1)) * b
        basis.append(sp.expand(q))
    return basis[k]


def kernel_at(x0, t):
    """Reproducing kernel of P_3 on [0,1] at x0: <K t^b> = x0^b for b = 0..3."""
    K = 0
    for k in range(4):
        Lk = monic_legendre(k, t)
        K += Lk.subs(t, x0) * Lk / sp.integrate(Lk * Lk, (t, 0, 1))
    return sp.expand(K)


def build(p, n, opts):
    A = [[sp.Integer(0)] * n for _ in range(n)]
    avars = []
    for i in range(n):
        for j in range(i):
            A[i][j] = sp.Symbol(f'a{i+1}_{j+1}')
            avars.append(A[i][j])
    c = [sp.Symbol(f'c{i+1}') for i in range(n)]
    d = [sp.Symbol(f'd{i+1}') for i in range(n)]
    b = [sp.Symbol(f'b{i+1}') for i in range(n)]
    flags = [o for o in opts.split(',') if o]
    # node substitutions, resolved to a final value for each c_k
    cval = list(c)
    for o in flags:
        if o[0] == 'R' and o != 'ROWS':
            i, j = int(o[1]), int(o[2])
            cval[j - 1] = ('ref', i - 1)
        elif o[0] == 'c' and '=' in o:
            k, v = o[1:].split('=')
            cval[int(k) - 1] = sp.Rational(Fraction(v).numerator, Fraction(v).denominator)

    def resolve(k, depth=0):
        assert depth < n
        v = cval[k]
        if isinstance(v, tuple):
            return resolve(v[1], depth + 1)
        return v
    cs = [resolve(k) for k in range(n)]
    bs = [d[i] * (1 - cs[i]) for i in range(n)] if 'bhat0' in flags else b
    vars_ = avars + [x for x in c if x in cs] + d + ([] if 'bhat0' in flags else b)

    def col(w):
        v = [sp.Integer(1)] * n
        for x in reversed(w):
            if x == 'C':
                v = [cs[i] * v[i] for i in range(n)]
            else:
                v = [sum(A[i][j] * v[j] for j in range(i)) for i in range(n)]
        return v
    polys = []
    for w in words_upto(p - 1):
        v = col(w)
        q = Qpoly(w)
        polys.append(sum(d[i] * v[i] for i in range(n)) - sp.Rational(integ(q).numerator, integ(q).denominator))
        if degw(w) <= p - 2 and not ('bhat0' in flags and 'dropb' in flags):
            # with bhat0, the b-condition of w is (d-condition of w) - (d-condition of Cw): in the ideal, so 'dropb'
            # may omit it without changing the ideal
            r = integ(q, True)
            polys.append(sum(bs[i] * v[i] for i in range(n)) - sp.Rational(r.numerator, r.denominator))
    C = lambda vec: [cs[i] * vec[i] for i in range(n)]
    Acol = lambda vec: [sum(A[i][j] * vec[j] for j in range(i)) for i in range(n)]
    rowA = lambda r: [sum(r[i] * A[i][j] for i in range(j + 1, n)) for j in range(n)]
    one = [sp.Integer(1)] * n
    cpow = lambda m: [cs[i] ** m for i in range(n)]
    nu = lambda m: [Acol(cpow(m))[i] - cs[i] ** (m + 2) / sp.Integer((m + 1) * (m + 2)) for i in range(n)]
    rho0 = [rowA(d)[j] - d[j] * (1 - cs[j]) ** 2 / 2 for j in range(n)]
    p1 = lambda x: ((1 - x) - (1 - x ** 3) / 3) / 2
    P2 = lambda x: ((1 - x) - (1 - x ** 4) / 4) / 3
    rho1 = [rowA([d[i] * cs[i] for i in range(n)])[j] - d[j] * p1(cs[j]) for j in range(n)]
    if 'rho0' in flags:
        polys += rho0
    if 'FF' in flags:
        n0, n1 = nu(0), nu(1)
        polys += [(cs[k] - cs[0]) * n0[k] for k in range(n)]
        polys += [n1[k] - cs[0] / 3 * n0[k] for k in range(n)]
    if 'TF' in flags:
        n0, n1, n2 = nu(0), nu(1), nu(2)
        polys += n0
        polys += [(cs[k] - cs[1]) * n1[k] for k in range(n)]
        polys += [n2[k] - cs[1] / 2 * n1[k] for k in range(n)]
    if 'ROWS' in flags:
        cn = cs[n - 1]
        polys += [(cs[j] - cn) * rho0[j] for j in range(n)]
        polys += [(1 - cn) ** 2 * rho1[j] - 2 * p1(cn) * rho0[j] for j in range(n)]
    for o in flags:
        if o.startswith('EROW') and o != 'EROW2':
            # branch END only: Fhat_3 = Fhat_4 = span{rho_1}; rho_1 is supported on the node class of the repeated pair,
            # whose node is c_i (i = the digit after EROW): (c_k - c_i) rho1_k = 0
            ii = int(o[4]) - 1
            polys += [(cs[k] - cs[ii]) * rho1[k] for k in range(n)]
    if 'EROW2' in flags:
        # rho_2 = lambda rho_1 (Fhat_4 = span{rho_1}): 2x2 minors rho2_j rho1_k - rho2_k rho1_j
        rho2 = [rowA([d[i] * cs[i] ** 2 for i in range(n)])[j] - d[j] * P2(cs[j]) for j in range(n)]
        polys += [rho2[j] * rho1[k] - rho2[k] * rho1[j] for j in range(n) for k in range(j + 1, n)]
    # ---- consequences of the dimension counts (NOTES.md Section 2(d)); auxiliary unknowns al*, be*, ga* ----
    t = sp.Symbol('t')
    L3, L4 = monic_legendre(3, t), monic_legendre(4, t)
    K0, K1 = kernel_at(0, t), kernel_at(1, t)
    ev = lambda P, x: P.subs(t, x)
    aux = []
    nu0v = nu(0)
    if 'XE6' in flags:      # END only: e_n = d_n K_1(C) 1 + al1 nu_0 1
        al1 = sp.Symbol('al1'); aux.append(al1)
        polys += [d[n - 1] * ev(K1, cs[k]) + al1 * nu0v[k] - (1 if k == n - 1 else 0) for k in range(n)]
    if 'XROWE' in flags:    # END only: d C^4 = d P(C) + ga1 rho_1, t^4 - P = L4 + be1 L3
        be1, ga1 = sp.Symbol('be1'), sp.Symbol('ga1'); aux += [be1, ga1]
        polys += [d[k] * (ev(L4, cs[k]) + be1 * ev(L3, cs[k])) - ga1 * rho1[k] for k in range(n)]
    if 'XCOLV' in flags or 'XCOLU' in flags:   # neither (x = nu_0 1) / START only (x = nu_1 1): C^4 1 = P(C) 1 + al2 x
        x = nu0v if 'XCOLV' in flags else nu(1)
        al2, be2 = sp.Symbol('al2'), sp.Symbol('be2'); aux += [al2, be2]
        polys += [ev(L4, cs[k]) + be2 * ev(L3, cs[k]) - al2 * x[k] for k in range(n)]
    if 'XROW0' in flags:    # neither: d C^4 = d P(C) + ga3 rho_0, t^4 - P = L4 + be3 L3
        be3, ga3 = sp.Symbol('be3'), sp.Symbol('ga3'); aux += [be3, ga3]
        polys += [d[k] * (ev(L4, cs[k]) + be3 * ev(L3, cs[k])) - ga3 * rho0[k] for k in range(n)]
    if 'XE1' in flags:      # START only: e_1^T = d K_0(C) + ga4 rho_0
        ga4 = sp.Symbol('ga4'); aux.append(ga4)
        polys += [d[k] * ev(K0, cs[k]) + ga4 * rho0[k] - (1 if k == 0 else 0) for k in range(n)]
    vars_ = vars_ + aux
    out = []
    for e in polys:
        e = sp.expand(e)
        if e == 0:
            continue
        P = sp.Poly(e, *vars_, domain='QQ')
        den = math.lcm(*[int(sp.Rational(co).q) for co in P.coeffs()])
        P = sp.Poly(P * den, *vars_, domain='ZZ')
        g = math.gcd(*[int(co) for co in P.coeffs()])
        P = sp.Poly(P.as_expr() / g, *vars_, domain='ZZ')
        out.append(P)
    # remove exact duplicates (up to sign)
    seen, res = set(), []
    for P in out:
        key = tuple(sorted(P.terms()))
        key2 = tuple(sorted((m, -co) for m, co in P.terms()))
        if key in seen or key2 in seen:
            continue
        seen.add(key)
        res.append(P)
    return vars_, res


def fmt(P, vars_, prime=0):
    terms = []
    for mon, co in P.terms():
        co = int(co)
        if prime:
            co %= prime
            if co == 0:
                continue
        m = '*'.join(f'{x}^{k}' if k > 1 else f'{x}' for x, k in zip(vars_, mon) if k > 0)
        terms.append(f'{co}*{m}' if m else f'{co}')
    s = '+'.join(terms).replace('+-', '-')
    assert '(' not in s and ')' not in s
    if prime:
        assert all(abs(int(t.split('*')[0])) < 2 ** 31 for t in s.replace('-', '+').split('+') if t)
    return s if s else '0'


if __name__ == '__main__':
    if sys.argv[1] == 'polys':
        p, n, opts = int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
        vars_, ps = build(p, n, opts)
        print(len(vars_), 'variables', len(ps), 'polynomials')
        for P in ps:
            print(P.as_expr())
        sys.exit()
    p, n, opts, form, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5]
    vars_, ps = build(p, n, opts)
    if form == 'ms':
        prime = int(sys.argv[6])
        body = [fmt(P, vars_, prime) for P in ps]
        body = [s for s in body if s != '0']
        with open(out, 'x') as f:
            f.write(','.join(str(v) for v in vars_) + '\n')
            f.write(f'{prime}\n')
            f.write(',\n'.join(body) + '\n')
    elif form == 'sing':
        body = [fmt(P, vars_) for P in ps]
        with open(out, 'x') as f:
            f.write(f'// gen7.py {p} {n} {opts}\n')
            f.write(f'ring R = 0, ({",".join(str(v) for v in vars_)}), dp;\n')
            f.write('ideal I =\n' + ',\n'.join(body) + ';\n')
    print(f'{out}: {len(vars_)} variables, {len(ps)} polynomials')
