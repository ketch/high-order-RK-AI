"""Assemble the 19-stage tableau from a point of the middle system, x11, c2 and a solution (r2, r3, h6) of the two
step-2 equations (t_19 = 0 and S1 - y S0 = 0); theta (mixing of stages 15, 16) is then rational:
u = theta/(1-theta) solves a LINEAR equation (the u^2 terms cancel), see NOTES.md.  Works in any exact field
(exact_halves.set_field)."""
import exact_halves as H
from point1 import full_point
def step2_eqs(L, R, X):
    S = H.join(L, R); t, s0, s1 = H.nonlinear(L, R, H.Q(0), S)
    return t, s1-(1-X[5])*s0, S
def theta(L, R, S):
    t0, s0, s1 = H.nonlinear(L, R, H.Q(0), S)
    tr3, tr4, e3, e4 = S['tr'][3], S['tr'][4], S['eta'][3], S['eta'][4]
    rest = s0-tr3*tr3/e3-tr4*tr4/e4
    c0 = rest*e4*e3+tr4*tr4*e3+e4*tr3*tr3
    c1 = -rest*e4*e4+tr4*tr4*(e3-e4)-2*e4*tr3*tr4
    u = -c0/c1
    return u/(1+u)
def build(mid, x11, c2, r2, r3, h6, check=True):
    X = full_point(*mid, x11)
    L = H.left_half(c2, X, x11); R = H.right_half(r2, r3, h6, X)
    t19, e2, S = step2_eqs(L, R, X)
    if check: assert H.iszero(t19) and H.iszero(e2), 'step-2 equations not satisfied'
    th = theta(L, R, S)
    if check: assert all(H.iszero(v) for v in H.nonlinear(L, R, th, S)), 'nonlinear equations not satisfied'
    A, b, c = H.tableau(L, R, th, S)
    return A, b, c, dict(X=X, th=th)
