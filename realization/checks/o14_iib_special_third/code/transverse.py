"""Group A: transverse centres (ed, uc, ns, di, ti, dz, tz).  Own code.

Usage: python3 transverse.py CENTRES_JSON TAG [TAG ...] [--perturb]

For each tag the candidate point (ChatGPT's centres.json, read as data) is checked in the whole algebra
A = F_p[k]/(h), p = 1000003, with own equations (eqs.py) and own charts:
  * h squarefree, the six rows and the boundary equation vanish in A;
  * the Jacobian of (six rows, boundary) in the seven chart variables is a unit (dz, tz: block form,
    see NOTES.md);
  * guards and the coordinate functions not on the boundary are units; orders read off;
  * the opening (k, X) varies along the germ: the tangent components dk, dX generate the unit ideal.
Hensel's lemma then gives deg h (times 6 for dz, tz) distinct characteristic-zero places.
"""
import sys
import time
from common import *  # noqa

COUNTS = dict(ed=1462, uc=1226, ns=423, di=418, ti=1032, dz=21, tz=52)
ELL = dict(ed=0, uc=0, ns=0, di=2, ti=-1, dz=0, tz=0)


def chart(tag):
    """Return f(vars7) -> [row1..row6, boundary] in the chart of the tag."""
    def f(v):
        kk, XX, d, t, s, b, c = v
        one = kk * 0 + 1
        n = eqs.nvals(kk, XX, one)
        if tag == 'di':        # d = 1/D, b = b_orig/D
            r = eqs.rows_chart(n, c, one, t, s, b, I=d)
            bd = d
        elif tag == 'ti':      # t = 1/T, s = s_orig/T, b = b_orig/T
            r = eqs.rows_chart(n, c, d, one, s, b, J=t)
            bd = t
        else:
            r = eqs.rows_chart(n, c, d, t, s, b)
            if tag == 'ed':
                bd = eqs.evalpoly(eqs.P()['E3'], (kk, XX), one)
            elif tag == 'uc':
                u = [eqs.evalpoly(eqs.P()['u%d' % i], (kk, XX), one) for i in range(3)]
                bd = u[0] + u[1] * d + u[2] * d * d
            elif tag == 'ns':
                bd = n[6]
            elif tag == 'dz':
                bd = d
            elif tag == 'tz':
                bd = t
        return r + [bd]
    return f


def solve_linear(A, rows_at, unknown_idx, base, nrows=6):
    """rows affine-linear in the unknowns at positions unknown_idx; find a unit minor and solve."""
    m = len(unknown_idx)
    pt = list(base)
    for i in unknown_idx:
        pt[i] = A.elt(0)
    r0 = rows_at(pt)[:nrows]
    cols = []
    for i in unknown_idx:
        q = list(pt)
        q[i] = A.elt(1)
        ri = rows_at(q)[:nrows]
        cols.append([a - b for a, b in zip(ri, r0)])
    import itertools
    for sel in itertools.combinations(range(nrows), m):
        M = [[cols[j][r] for j in range(m)] for r in sel]
        d = det_berkowitz(M, A.elt(1), A.elt(0))
        if d.is_unit():
            # Cramer
            sol = []
            for j in range(m):
                Mj = [row[:] for row in M]
                for a, r in enumerate(sel):
                    Mj[a][j] = -r0[r]
                sol.append(det_berkowitz(Mj, A.elt(1), A.elt(0)) / d)
            for i, x in zip(unknown_idx, sol):
                pt[i] = x
            return pt
    raise AssertionError('no unit minor for the linear unknowns')


def run(tag, data, perturb=False):
    t0 = time.time()
    h = data[0]
    assert is_squarefree(h, P), 'h not squarefree'
    A = Algebra(h, P)
    assert A.n == COUNTS[tag], (A.n, COUNTS[tag])
    kk = A.elt(data[1])
    assert not (kk - A.gen()), 'k is not the generator'
    v = [A.elt(x) for x in data[1:]]
    Z = A.elt(0)
    if tag in ('ed', 'uc', 'ns'):
        pt = v
    elif tag == 'di':          # data k, X, T, s, c
        pt = [v[0], v[1], Z, v[2], v[3], Z, v[4]]
        pt = solve_linear(A, chart(tag), [5], pt)
    elif tag == 'ti':          # data k, X, D, c
        pt = [v[0], v[1], v[2], Z, Z, Z, v[3]]
        pt = solve_linear(A, chart(tag), [4, 5], pt)
    elif tag == 'dz':          # data k, X, T, s, b
        pt = [v[0], v[1], Z, v[2], v[3], v[4], Z]
    elif tag == 'tz':          # data k, X, D, s, b
        pt = [v[0], v[1], v[2], Z, v[3], v[4], Z]
    if perturb:
        pt[1] = pt[1] + 1
    f = chart(tag)
    zero_scale_chart = tag in ('dz', 'tz')
    vals = f(pt)
    if zero_scale_chart:
        ok = not any(x for x in vals[1:])
    else:
        ok = not any(x for x in vals)
    if not ok:
        raise AssertionError('%s: equations do not vanish in the algebra' % tag)
    kk, XX, d, t, s, b, c = pt
    one = A.elt(1)
    out = {'tag': tag, 'deg_h': A.n}
    # guards on the opening
    Dl = eqs.evalpoly(eqs.P()['Delta'], (kk, XX), one)
    for x, w in ((kk, 'k'), (kk - 1, 'k-1'), (XX, 'X'), (Dl, 'Delta')):
        unit(x, w)
    n = eqs.nvals(kk, XX, one)
    E = [eqs.evalpoly(eqs.P()['E%d' % i], (kk, XX), one) for i in range(4)]
    u = [eqs.evalpoly(eqs.P()['u%d' % i], (kk, XX), one) for i in range(3)]
    # orders (vX, vE3, vn6, vD, vu, vT, vc, vDelta)
    vec = [0, 0, 0, 0, 0, 0, 0, 0]
    if tag != 'ns':
        unit(n[6], 'n6')
    else:
        vec[2] = 1
    if tag not in ('ed', 'di'):
        unit(E[3], 'E3')
    elif tag == 'ed':
        vec[1] = 1
    else:  # di: E3 = -I (E2 + E1 I + E0 I^2)  => v(E3) = 1 iff E2 unit
        unit(E[2], 'E2 at di')
        vec[1] = 1
    if tag in ('ed', 'ns', 'dz', 'tz'):
        uu = u[0] + u[1] * d + u[2] * d * d
        unit(uu, 'u')
    elif tag == 'uc':
        vec[4] = 1
    elif tag == 'di':
        unit(u[2], 'u2 at di')   # u = D^2 (u2 + u1 I + u0 I^2): v(u) = -2
        vec[4] = -2
    elif tag == 'ti':
        Tn = eqs.evalpoly(eqs.P()['Tn'], (kk, XX, d), one)
        unit(Tn, 'T numerator at ti')     # T = Tn/u, v(T) = -1  => v(u) = 1
        uu = u[0] + u[1] * d + u[2] * d * d
        assert not uu, 'u must vanish at ti'
        vec[4] = 1
    if tag == 'di':
        vec[3] = -1
    elif tag == 'dz':
        vec[3] = 1
    else:
        unit(d, 'D')
    if tag == 'ti':
        vec[5] = -1
    elif tag == 'tz':
        vec[5] = 1
    else:
        unit(t, 'T')
    # Jacobian
    J, _ = jacobian(f, pt, A)
    if not zero_scale_chart:
        det = det_berkowitz(J, one, A.elt(0))
        unit(det, 'Jacobian')
        unit(c, 'c')
        # opening varies: tangent of the six rows; components = signed 6x6 minors
        mk = minor(J, range(6), [1, 2, 3, 4, 5, 6], A)
        mX = minor(J, range(6), [0, 2, 3, 4, 5, 6], A)
        assert units_ideal([mk, mX]), 'opening constant on some germ'
        out['k_etale'] = mk.is_unit()
        nscale = 1
        # o_p = 0 : some y_j = c^(j-1) n_j is a unit (c unit)
        assert units_ideal([n[j] for j in range(1, 7)]), 'o_p > 0'
    else:
        # rows 2..6 and boundary do not depend on c at the centre: the c-column vanishes
        for r in range(1, 7):
            assert not J[r][6], 'c column nonzero'
        det6 = det_berkowitz([row[:6] for row in J[1:7]], one, A.elt(0))
        unit(det6, '6x6 Jacobian')
        # row 1 as a polynomial in c: interpolate from 8 values
        vals_c = []
        for cc in range(8):
            q = list(pt)
            q[6] = A.elt(cc)
            vals_c.append(f(q)[0])
        coef = interpolate(vals_c, A)
        assert not coef[7], 'row 1 has degree 7 in c'
        unit(coef[6], 'leading coeff of row 1 in c')
        unit(coef[0], 'constant coeff of row 1 in c')
        disc = sylvester_res(coef[:7], [coef[i] * i for i in range(1, 7)], A)
        unit(disc, 'discriminant of row 1 in c')
        # opening varies: kernel of 5x6 (rows 2..6) in (k,X,D,T,s,b)
        J5 = [row[:6] for row in J[1:6]]
        mk = minor(J5, range(5), [1, 2, 3, 4, 5], A)
        mX = minor(J5, range(5), [0, 2, 3, 4, 5], A)
        assert units_ideal([mk, mX]), 'opening constant on some germ'
        nscale = 6
        assert units_ideal([n[j] for j in range(1, 7)]), 'o_p > 0'
    # separation from the q and j recurrence bases and Pure support (Delta unit above)
    qb = 6 * kk * kk - 15 * kk + 10
    jb = 18 * kk * kk * kk - 39 * kk * kk + 25 * kk - 3
    out['q_base_unit'] = qb.is_unit()
    out['j_base_unit'] = jb.is_unit()
    out['X_minus_half_unit'] = (2 * XX - 1).is_unit()
    out['places'] = A.n * nscale
    out['orders'] = vec
    out['ell'] = ELL[tag]
    out['sum_ell'] = ELL[tag] * A.n * nscale
    out['seconds'] = round(time.time() - t0, 1)
    return out


def interpolate(vals, A):
    """Coefficients (in A) of the polynomial of degree < len(vals) through (i, vals[i]) i=0..m-1."""
    import sympy as sp
    m = len(vals)
    x = sp.symbols('x')
    coef = [A.elt(0) for _ in range(m)]
    for i in range(m):
        L = sp.Poly(sp.prod([(x - j) for j in range(m) if j != i]), x)
        den = int(sp.prod([(i - j) for j in range(m) if j != i]))
        inv = pow(den % A.p, A.p - 2, A.p)
        for e, cf in zip(range(L.degree(), -1, -1), L.all_coeffs()):
            coef[e] = coef[e] + vals[i] * ((int(cf) * inv) % A.p)
    return coef


def sylvester_res(f, g, A):
    """Resultant of polynomials with coefficient lists f, g (ascending) over A, via Sylvester det."""
    df, dg = len(f) - 1, len(g) - 1
    N = df + dg
    Z = A.elt(0)
    M = []
    for i in range(dg):
        row = [Z] * N
        for j, a in enumerate(reversed(f)):
            row[i + j] = a
        M.append(row)
    for i in range(df):
        row = [Z] * N
        for j, a in enumerate(reversed(g)):
            row[i + j] = a
        M.append(row)
    return det_berkowitz(M, A.elt(1), Z)


if __name__ == '__main__':
    path = sys.argv[1]
    perturb = '--perturb' in sys.argv
    for tag in [a for a in sys.argv[2:] if not a.startswith('--')]:
        data = load_candidates(tag, path)
        try:
            log(run(tag, data, perturb))
        except AssertionError as e:
            log('REJECTED', tag, 'perturbed' if perturb else '', str(e))
