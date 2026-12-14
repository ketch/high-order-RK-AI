"""Fast construction of the blow-up systems of blowup.py with sparse polynomial rings (same equations).

See blowup.py for the mathematics.  Rows are scaled by units (powers of r, d0, and by e in case C) so that
they are polynomials; then the leading coefficient in the parameter is taken, after subtracting
multiples of Yeq where a leading term is a multiple of the leading term of Yeq (an invertible change of
the system).
"""
import os
import sys
from fractions import Fraction
import sympy as sp
from sympy.polys.rings import ring
from sympy.polys.domains import QQ

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import eqs  # noqa: E402
from model import THETA  # noqa: E402

R, e, t, z, w, a, y, W, F, B, H, Z, l, lam, mu, kj, X = ring(
    'e,t,z,w,a,y,W,F,B,H,Z,l,lam,mu,kj,X', QQ)
JCUBIC = 18 * kj**3 - 39 * kj**2 + 25 * kj - 3
d0 = 6 * X**2 - 15 * X + 10
NAMES = {'e': e, 't': t, 'z': z, 'w': w, 'a': a, 'y': y, 'W': W, 'F': F, 'B': B, 'H': H, 'Z': Z,
         'l': l, 'lam': lam, 'mu': mu, 'kj': kj, 'X': X}


def jred(f):
    return f.rem([JCUBIC]) if f else f


def jinv(f):
    """inverse of a polynomial in kj modulo the cubic (exact, via sympy gcdex)."""
    s = sp.Symbol('kj')
    fe = sp.Poly(f.as_expr(), s) if f.as_expr().has(s) else sp.Poly(f.as_expr(), s)
    sinv, _, g = sp.gcdex(fe, sp.Poly(18 * s**3 - 39 * s**2 + 25 * s - 3, s))
    assert g.degree() == 0
    return R(sp.expand(sinv.as_expr() / g.as_expr()).subs(s, sp.Symbol('kj')))


def nvals_ring(kk_num, kk_den4, XX):
    """d * n_j(kk_num/kk_den, XX) with d = kk_den^4 (kk_den4 = (kk_den, 4))."""
    den, pw = kk_den4
    out = [None]
    for j in range(1, 7):
        acc = R(0)
        for (ea, eb), cf in eqs.P()['n%d' % j]:
            acc += cf * kk_num**ea * den**(pw - ea) * XX**eb
        out.append(acc)
    return out


def j_centre():
    import blowup as bu
    rp, Sp = bu.check_j_centre()
    return R(sp.expand(rp)), R(sp.expand(Sp))


def build(base, case):
    if base == 'pure':
        r, S = X, R(0)
        Lj = {j: R(1) for j in range(0, 7)}
    else:
        r, S = j_centre()
        Lj = {1: R(1)}
        for j in range(2, 7):
            Lj[j] = jred(Lj[j - 1] * j * jinv(R(j) - S))
        Lj[0] = 1 - S
    L0 = Lj[0]
    if case == 'C':
        par, tt = e, e**2
        lamv = lam
        zz, ww, bbv, hh = e * ((S + 2) * w + e * l), w, e * B, e * H
        # s = 2 + S + 1/e, b = -(1+S)/e + bbv : rows are affine in (s, b); multiply rows by e
        sE, bE = (2 + S) * e + 1, -(1 + S) + e * bbv
        escale = e
    else:
        par, tt = t, t
        lamv = R(1)
        if case == 'A':
            zz, ww, aa, bbv, hh = z, t * W, t * F, t * B, t * H
        else:
            zz, ww, aa, bbv, hh = t * Z, t * W, a, t * B, t * H
        sE, bE = 2 + S + aa, -(1 + S) * aa + bbv
        escale = R(1)
    if base == 'pure':
        n = nvals_ring(4 * X**3 - 9 * X**2 + 5 * X + tt * lamv, (d0, 4), X)
        unknown_base = ['X']
    else:
        n = nvals_ring(kj + tt * lamv, (R(1), 4), R(Fraction(1, 2)) + tt * mu)
        n = [None] + [jred(x) for x in n[1:]]
        unknown_base = ['mu']
    D = r * (1 + zz)
    T = r * (1 + ww)
    # scaled quantities: Nr_j = r n_j (j>=1), Nr_0 = n_1 (L0 + h)  (= r n_0)
    Nr = [n[1] * (L0 + hh)] + [r * n[j] for j in range(1, 7)]

    def rows_affine(sv, bv, sc):
        """rows with s -> sv, b -> bv, and terms free of (s, b) multiplied by sc."""
        rho_c = [None] * 7   # rho_j = j T Nr_{j-1} - (j+2) Nr_j * sc + sv Nr_j
        for j in range(1, 7):
            rho_c[j] = sc * j * T * Nr[j - 1] - sc * (j + 2) * Nr[j] + sv * Nr[j]
        # rho_0 * r^6 = sum theta_j y^j r^(6-j) rho_j
        rho0 = sum((THETA[j] * y**j * r**(6 - j) * rho_c[j] for j in range(1, 7)), R(0))
        rows = [D * rho0 - 2 * r**6 * rho_c[1] - bv * r**6 * Nr[1]]
        for j in range(2, 7):
            rows.append(j * D * rho_c[j - 1] - (j + 1) * rho_c[j] - bv * Nr[j])
        return rows
    rows = rows_affine(sE, bE, escale)
    yeq = sum((THETA[j] * y**j * r**(6 - j) * n[j] for j in range(1, 7)), R(0)) - n[1] * r**5 * (L0 + hh)
    full = [jred(x) if base == 'j' else x for x in rows + [yeq]]

    pidx = R.gens.index(par)

    def lead(f):
        best = None
        for mon, cf in f.terms():
            dg = mon[pidx]
            if best is None or dg < best:
                best = dg
        if best is None:
            return None
        g = R(0)
        for mon, cf in f.terms():
            if mon[pidx] == best:
                m2 = list(mon)
                m2[pidx] = 0
                g += R({tuple(m2): cf})
        return best, g
    ylead = lead(full[6])
    if base == 'j':
        # make the leading term of Yeq monic in y over Q(kj) (multiply Yeq by a unit of Q(kj))
        yi = R.gens.index(y)
        dmax = max(m[yi] for m in ylead[1].monoms())
        lc = R(0)
        for mon, cf in ylead[1].terms():
            if mon[yi] == dmax:
                m2 = list(mon)
                m2[yi] = 0
                lc += R({tuple(m2): cf})
        inv = jinv(lc)
        full[6] = jred(full[6] * inv)
        ylead = lead(full[6])
    out = []
    for f in full[:6]:
        for _ in range(6):
            dg, cf = lead(f)
            q, rem = cf.div([ylead[1]])
            if base == 'j':
                rem = jred(rem)
            ok = (rem == 0)
            if not ok and base == 'pure':
                # allow a denominator that is a power of X (a unit)
                for kpow in range(1, 20):
                    q, rem = (cf * X**kpow).div([ylead[1]])
                    if rem == 0:
                        f = f * X**kpow
                        cf = cf * X**kpow
                        ok = True
                        break
            if not ok:
                break
            if dg < ylead[0]:
                f = f * par**(ylead[0] - dg)
                dg = ylead[0]
            f = f - q[0] * par**(dg - ylead[0]) * full[6]
            if base == 'j':
                f = jred(f)
        out.append(lead(f))
    out.append(ylead)
    if case == 'A':
        unk = ['z', 'y', 'W', 'F', 'B', 'H']
    elif case == 'B':
        unk = ['a', 'y', 'Z', 'W', 'B', 'H']
    else:
        unk = ['w', 'y', 'l', 'B', 'H', 'lam']
    return out, unk + unknown_base, dict(r=r, S=S, L=Lj)


def strip(f, base):
    """Remove the content: pure -> content in Q[X]; j -> rational content."""
    if base == 'pure':
        fe = f.as_expr()
        Xs = sp.Symbol('X')
        others = sorted(fe.free_symbols - {Xs}, key=str)
        Pg = sp.Poly(fe, *others)
        from functools import reduce
        cont = reduce(sp.gcd, [sp.Poly(cf, Xs).as_expr() for cf in Pg.coeffs()])
        return R(sp.expand(sp.cancel(fe / cont))), sp.factor(cont)
    c = f.content()
    return f.quo_ground(c), c


if __name__ == '__main__':
    import time
    t0 = time.time()
    base, case = sys.argv[1], sys.argv[2]
    out, unk, info = build(base, case)
    print('r', info['r'], 'S', info['S'], 'time', round(time.time() - t0, 1))
    for i, (dg, f) in enumerate(out):
        f2, c = strip(f, base)
        print('eq', i + 1, 'order', dg, 'content', c, 'terms', len(f2.terms()),
              'vars', sorted(str(s) for s in f2.as_expr().free_symbols))
