"""Spine systems with a general polynomial left weight (generalized Butcher S_n conditions).

Notation.  Explicit s-stage method (b, A, c = A1), C = diag(c).  For a word w in {A, C} of length
<= N (N = p-2 for order p) the spine condition is
        b^T w c = Phi_omega(w) := int_0^1 omega(t) (w . t)(t) dt,
where A acts on polynomials as J f = int_0^t f and C as multiplication by t.  omega = (1-t)^n/n! gives
Butcher's S_n spine conditions (Sp_n(p,s)); omega = 1 is ordinary order.
Here omega may depend linearly on a free parameter alpha:  omega_alpha = alpha*w1 - w2  (w1, w2 given
polynomials), and alpha is an extra unknown (appended after the spinejit unknowns).

Uses analysis/sp912/spinejit.py for the word vectors and their derivatives (same word order).
"""
import os, sys
from fractions import Fraction
here = os.path.dirname(os.path.abspath(__file__))
for d in (os.path.join(here, "..", "sp912"), os.path.expanduser("~/rk_sp912")):
    sys.path.insert(0, d)
import numpy as np
from spinejit import Spine


def poly_int01(p):  # p: list of Fractions, coefficients of t^0, t^1, ...
    return sum(c / (k + 1) for k, c in enumerate(p))


def poly_mul(p, q):
    r = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return r


def word_polys(par, op):
    """exact images of the word vectors: word 0 -> t; A -> J, C -> t*."""
    P = [[Fraction(0), Fraction(1)]]
    for w in range(1, len(par)):
        q = P[par[w]]
        if op[w] == 0:
            P.append([Fraction(0)] + [c / (k + 1) for k, c in enumerate(q)])
        else:
            P.append([Fraction(0)] + list(q))
    return P


def phis(par, op, omega):
    return np.array([float(poly_int01(poly_mul(omega, pw))) for pw in word_polys(par, op)])


class GSpine:
    """Residual/Jacobian of b^T w c = alpha*Phi_{w1}(w) - Phi_{w2}(w) for |w| <= p-2, s stages.
    If w1 is None, the weight is fixed: omega = w2 (no alpha unknown; target +Phi_{w2})."""

    def __init__(self, s, p, w1, w2):
        self.sp = Spine(s, p, 0)
        self.s, self.p = s, p
        par, op = self.sp.par, self.sp.op
        self.fix = w1 is None
        self.P2 = phis(par, op, w2)
        self.P1 = np.zeros_like(self.P2) if self.fix else phis(par, op, w1)
        self.sig = np.abs(self.P1) + np.abs(self.P2)
        self.nx = self.sp.nx + (0 if self.fix else 1)
        self.nw = self.sp.nw

    def target(self, alpha):
        return self.P2.copy() if self.fix else alpha * self.P1 - self.P2

    def __call__(self, x):
        sp = self.sp; s = self.s
        xs = x[:sp.nx]
        alpha = 0.0 if self.fix else x[-1]
        sp(xs)  # fills sp.V (nw x s), sp.dV (nw x s x nca)
        b = np.zeros(s); b[1:] = xs[-(s - 1):]
        V = sp.V; dV = sp.dV
        r = (V @ b - self.target(alpha)) / self.sig
        nca = dV.shape[2]
        J = np.zeros((self.nw, self.nx))
        J[:, :nca] = np.einsum("i,wiq->wq", b, dV) / self.sig[:, None]
        J[:, nca:sp.nx] = V[:, 1:] / self.sig[:, None]
        if not self.fix:
            J[:, -1] = -self.P1 / self.sig
        return r, J

    def res(self, x):
        return self(x)[0]
