"""Step 2 (the three nonlinear equations) modulo a prime at an F_p point of the middle system.
Functions of one variable are computed exactly in F_p(z) (fields.RF)."""
import flint
from fractions import Fraction as Fr
import exact_halves as H
import fields
from point1 import full_point
def setup(p):
    fields.RF.p = p
def left_right(Xl, x11, c2, r2, r3, h6):
    """Xl: (a, x6, x8, x9, x10, d, h8, rho, sig); returns L, R, S"""
    L = H.left_half(c2, Xl, x11); R = H.right_half(r2, r3, h6, Xl); S = H.join(L, R)
    return L, R, S
def eqs(L, R, S, Xl):
    """t_19 and S1 - y S0 (th eliminated; y = 1 - d is the node of stages 15, 16), and S0, the data for th"""
    t, s0, s1 = H.nonlinear(L, R, H.Q(0), S)
    y = 1-Xl[5]
    return t, s1-y*s0, s0
def degrees(f):
    return f.n.degree(), f.d.degree()
