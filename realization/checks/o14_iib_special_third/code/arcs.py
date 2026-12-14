"""Group C: the poles of xi off the Newton groups (l = 1, 5, 6) and the s = 11 arc.  Own code.

Arc charts (own equations; the centres of cn.dat/ct.dat are read as candidate data only):
  l = 1, 5, 6:  parameter v = 1/c,  T = v^l a;  for l = 1, 5 also n6 = v eta (eta a new unknown, the
                equation n6(k, X) - v eta = 0 is added and n6 is replaced by v eta in the rows).
  s = 11 arc:   parameter c itself (centre c = 0).
Each row is multiplied by the power of v that makes it a polynomial with nonzero constant term (as a
polynomial identity); the leading system must have an invertible Jacobian at the centre in the number
field.  The branch is then solved order by order exactly (chord iteration with the inverse leading
Jacobian), and Xi and Psi are computed as exact Laurent series by xipsi.py.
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
from series import NF, LS  # noqa: E402

Rv, vv, kk, XX, DD, aa, ss, bb, et = ring('v,k,X,D,a,s,b,eta', QQ)


def read_dat(path):
    rows = []
    for line in open(path):
        f = line.split()
        n = int(f[0])
        rows.append([Fraction(int(f[1 + 2 * i]), int(f[2 + 2 * i])) for i in range(n)])
    return rows  # base, k, X, D, s, b  (coefficients ascending in k)


def rows_ring(l, q, use_eta, cscale=True):
    """Six rows as ring elements in (v, k, X, D, a, s, b, eta), with c = 1/v, T = v^l a.
    Rows are multiplied by v^7 to clear 1/v; returns list including the eta equation if used."""
    n = [None]
    for j in range(1, 7):
        acc = Rv(0)
        for (ea, eb), cf in eqs.P()['n%d' % j]:
            acc += cf * kk**ea * XX**eb
        n.append(acc)
    extra = []
    if use_eta:
        extra.append(n[6] - vv * et)
        n[6] = vv * et
    T = vv**l * aa
    # n0 * v^6 = sum theta_j v^(6-j) n_j
    n0v = sum((THETA[j] * vv**(6 - j) * n[j] for j in range(1, 7)), Rv(0))
    nnv = [n0v] + [vv**6 * n[j] for j in range(1, 7)]      # v^6 * n_j
    rho = [None] * 7
    for j in range(1, 7):
        rho[j] = j * T * nnv[j - 1] - ((j + 2) - ss) * nnv[j]          # v^6 rho_j
    rho0 = sum((THETA[j] * vv**(6 - j) * rho[j] for j in range(1, 7)), Rv(0))   # v^12 rho_0
    rows = [DD * rho0 - 2 * vv**6 * rho[1] - bb * vv**6 * nnv[1]]           # v^12 row1
    for j in range(2, 7):
        rows.append(j * DD * rho[j - 1] - (j + 1) * rho[j] - bb * nnv[j])  # v^6 row_j
    return rows + extra


def lead_split(f):
    """(e, leading coefficient polynomial, f) for the v-adic leading term of f."""
    best = min(m[0] for m in f.monoms())
    g = Rv(0)
    for mon, cf in f.terms():
        if mon[0] == best:
            g += Rv({(0,) + mon[1:]: cf})
    return best, g


# ---------------------------------------------------------------- number field and evaluation helpers
def make_field(base):
    """base: rational coefficients ascending in k.  Returns (K, k-as-element)."""
    from math import lcm
    den = 1
    for c in base:
        den = lcm(den, c.denominator)
    b = [int(c * den) for c in base]
    n = len(b) - 1
    ln = b[-1]
    # alpha = ln * k is a root of the monic integral polynomial sum b_i ln^(n-1-i) alpha^i
    m = [b[i] * ln**(n - 1 - i) for i in range(n)] + [1]
    if n == 0:
        raise ValueError
    K = NF(m)
    kel = K.gen() * Fraction(1, ln)
    return K, kel


def poly_at(K, coeffs, kel):
    acc = K.zero
    for c in reversed(coeffs):
        acc = acc * kel + K(c)
    return acc


def eval_ring(f, vals, K):
    """evaluate a ring element of Rv at vals (dict index->NFE) ; variables (v,k,X,D,a,s,b,eta)."""
    acc = K.zero
    for mon, cf in f.terms():
        tm = K(Fraction(int(cf.numerator), int(cf.denominator)))
        for i, e in enumerate(mon):
            if e:
                tm = tm * (vals[i] if e == 1 else pw(vals[i], e))
        acc = acc + tm
    return acc


def pw(x, e):
    r = x
    for _ in range(e - 1):
        r = r * x
    return r


def nvals_series(kS, XS, K, prec):
    one = LS.const(K, K.one, prec)
    kp, xp = [one], [one]
    for _ in range(4):
        kp.append(kp[-1] * kS)
        xp.append(xp[-1] * XS)
    out = [None]
    for j in range(1, 7):
        acc = None
        for (ea, eb), cf in eqs.P()['n%d' % j]:
            tm = kp[ea] * xp[eb] * cf
            acc = tm if acc is None else acc + tm
        out.append(acc)
    return out


def rows11_ring():
    """s = 11 arc: rows with c = v (parameter), T = a; ring version (for leading terms)."""
    n = [None]
    for j in range(1, 7):
        acc = Rv(0)
        for (ea, eb), cf in eqs.P()['n%d' % j]:
            acc += cf * kk**ea * XX**eb
        n.append(acc)
    return eqs.rows_chart(n, vv, DD, aa, ss, bb)
