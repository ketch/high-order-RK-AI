"""Exact algebraic specification of the 19-stage classical RK method.

The three real root choices are specified in README.md.  The polynomial and
rational functions here can be evaluated in exact fields or using enclosures.
The argument H supplies the project's polynomial operations and half-tableaux.
"""
from fractions import Fraction
from math import factorial
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
EXACT = ROOT / 'realization/one_more/order12_exact'
BALL = ROOT / 'realization/checks/one_more_order12_nonlinear'
sys.path.insert(0, str(EXACT))
sys.path.insert(0, str(BALL))

# Descending coefficients.
P = (2415265875, -9861711750, 17807355225, -18756500400, 12805145925,
     -5957353050, 1933553655, -440652480, 69937520, -7535520, 522908,
     -20976, 368)
C11 = Fraction(93, 250)
R2 = Fraction(427, 1000)
ALPHA = Fraction(191, 500)
PROBES = (Fraction(3, 5), Fraction(2, 3))


def polynomial(coefficients, x):
    value = 0
    for coefficient in coefficients:
        value = value*x + coefficient
    return value


def middle(H, d):
    D = polynomial((165, -180, 54, -4), d)
    B = -4*(3*d-1)*polynomial((15, -11, 1), d)/D
    C = 2*polynomial((297, -308, 87, -6), d)/(11*D)
    E = -4*polynomial((55, -55, 15, -1), d)/(55*D)
    a = E*(6*B*B-21*C)/(9*C*C-7*E*B-2*C*B*B)
    x = -B-3*a/2
    m = a/2
    Q = H.Q
    zero, one = Q(0), Q(1)
    # F'(t) = t(t-a)(t-m)(t-x); the arbitrary normalization cancels.
    F = H.J([zero, E, C, B, one])
    q, q2, _ = H.qq(a)
    I = H.J(q2)
    T = H.ev(I, x)/H.ev(I, a)
    U = (H.ev(I, m)-(m-x)*H.ev(q, m)*H.ev(q, m))/H.ev(I, a)
    N = H.mul(H.mul([zero, one], [-a, one]), H.mul([-x, one], [-m, one]))
    leg = [zero] + [Q((-1)**k * k * factorial(6+k)
                       // (factorial(k)**2 * factorial(6-k)))
                    for k in range(1, 7)]

    def traces(f):
        derivative = [j*f[j] for j in range(1, len(f))]
        at_a = H.ev(derivative, a)
        return [derivative[0], H.ev(derivative, x)-T*at_a,
                H.ev(derivative, m)-U*at_a]

    def det(z):
        r, s, v = traces(H.sh(N, z)), traces(H.sh([zero]+N, z)), traces(leg)
        return sum((v[j]*(r[(j+1)%3]*s[(j+2)%3]-r[(j+2)%3]*s[(j+1)%3])
                    for j in range(3)), zero)

    w, lo, hi = det(zero), det(-one), det(one)
    u, v = (hi+lo)/2-w, (hi-lo)/2
    # z^2 + l*z + k = 0 at stages 9 and 10.
    l, k = v/u, w/u
    q, q2, qd = H.qq(d)
    JF, F2 = H.J(F), H.sh(F, Q(C11))
    h8 = H.pair([zero]+q2, F2)/H.pair(q2, F2)
    rho = -H.pair(qd, JF)/H.pair([zero]+qd, JF)
    sig = -(H.pair(qd, F2)+rho*H.pair([zero]+qd, F2))/H.pair(q2, F2)
    return a, x, l, k, (d, h8, rho, sig)


def make_left(H, mid, z):
    a, x, l, k, right_parameters = mid
    X = [a, x, a/2, z, -l-z, *right_parameters]
    L = H.left_half(a*H.Q(ALPHA), X, H.Q(C11))
    return L, X


def tail(H, L, X, h):
    """For h=h6 recover r3, then evaluate the single remaining equation."""
    def right(r):
        R = H.right_half(H.Q(R2), r, h, X)
        return R, H.join(L, R)

    ra, rb = [H.Q(p) for p in PROBES]
    _, sa = right(ra)
    _, sb = right(rb)
    ta, tb = sa['tr'][0], sb['tr'][0]
    # t19(r) = alpha + beta/r for fixed h.
    r = (ta-tb)/(ta/rb-tb/ra)
    R, S = right(r)
    e, t, y = S['eta'], S['tr'], S['y']
    y0 = 1-X[5]
    weights = [(S['b1'][j]*L.t[j]*L.t[j], L.c[j]) for j in H.WL]
    weights.extend((t[i]*t[i]/e[i], y[i]) for i in (0, 1, 2, 5, 6, 7))
    residual = sum((w*(node-y0) for w, node in weights), H.Q(0))
    rest = sum((w for w, node in weights), H.Q(0))
    K = rest + t[4]*t[4]/e[4]
    u = -(K*e[3]+t[3]*t[3])/(t[4]*t[4]*e[3]/e[4]-K*e[4]-2*t[3]*t[4])
    return residual, r, u/(1+u), R, S


def tableau(H, d, z, h):
    """Rational formulas for all entries, given the three selected roots."""
    L, X = make_left(H, middle(H, d), z)
    _, _, theta, R, S = tail(H, L, X, h)
    return H.tableau(L, R, theta, S)
