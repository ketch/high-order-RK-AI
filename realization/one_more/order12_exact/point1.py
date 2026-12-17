"""From a point (v6, v8, a, v10, d) of the middle system and a value of x11, recover the full step-1 point
X = (a, x6, x8, x9, x10, d, h8, rho, sig) in any field (exact_halves arithmetic), and check the 9 equations.
On the middle system pair(w, JF) = 0 for w in <q^2, s q^2, J q^2>, hence also pair(J q^2, F) = pair(J q^2, tF) = 0,
so x11 is free and h8, rho, sig follow from the remaining three join equations (linear for fixed x11)."""
import exact_halves as H
def left_x(v6, v8, a, v10):
    v9 = v6*(6*v6**2*v8 - 6*v6**2 - 15*v6*v8 + 14*v6 + 11*v8 - 10)/(6*v6**3*v8 - 6*v6**3 - 15*v6**2*v8 + 15*v6**2 + 10*v6*v8 - 11*v6 + v8)
    return a, a*v6, a*v8, a*v9, a*v10
def full_point(v6, v8, a, v10, d, x11):
    Q = H.Q
    a, x6, x8, x9, x10 = left_x(v6, v8, a, v10)
    F = H.left_functionals(a, x6, x8, x9, x10, x11)
    f5 = F['f5']; q, q2, qd = H.qq(d)
    JF = H.J(f5); F2 = H.sh(f5, x11)
    sq2 = [Q(0)]+q2; sqd = [Q(0)]+qd
    h8 = H.pair(sq2, F2)/H.pair(q2, F2)
    rho = -H.pair(qd, JF)/H.pair(sqd, JF)
    sig = -(H.pair(qd, F2)+rho*H.pair(sqd, F2))/H.pair(q2, F2)
    return [a, x6, x8, x9, x10, d, h8, rho, sig]
def middle_residuals(v6, v8, a, v10, d):
    a_, x6, x8, x9, x10 = left_x(v6, v8, a, v10)
    F = H.left_functionals(a_, x6, x8, x9, x10, H.Q(0))
    q, q2, qd = H.qq(d); JF = H.J(F['f5'])
    return F['E']+[H.pair(w, JF) for w in (q2, [H.Q(0)]+q2, H.J(q2))]
def check(X, x11): return H.linear_system(X, x11)
