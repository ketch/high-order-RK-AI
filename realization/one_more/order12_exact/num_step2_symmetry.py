import sys
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from fractions import Fraction as Fr
mp.mp.dps = 60
import exact_halves as H
H.set_field(lambda x: mp.mpf(x.numerator)/x.denominator if isinstance(x, Fr) else mp.mpf(x)); H.TOL = mp.mpf(10)**-40
from point1 import *
from construct import step2_eqs
a0 = mp.mpf('0.5812831269209576648550754484440414294346')
P = [mp.mpf('0.0895712271087318984865815449557465952189')/a0, mp.mpf('1.0692547821613173417889331554415531475925')/a0, a0, mp.mpf('0.9072103354443564665068454917063468677298')/a0, mp.mpf('0.4491550041968610732082000184218617664891')]
def Fm(x): r = middle_residuals(*x); return [r[1], r[2], r[3], r[4], r[5]]
for it in range(4):
    f0 = Fm(P); Jm = mp.matrix(5, 5); h = mp.mpf(10)**-30
    for j in range(5):
        Y = list(P); Y[j] += h; fj = Fm(Y)
        for i in range(5): Jm[i, j] = (fj[i]-f0[i])/h
    dx = mp.lu_solve(Jm, mp.matrix(f0)); P = [P[i]-dx[i] for i in range(5)]
x11 = mp.mpf(2)/5
X = full_point(*P, x11); L = H.left_half(P[2]/3, X, x11)
h6 = mp.mpf('0.78')
def t19(r2, r3):
    R = H.right_half(r2, r3, h6, X); t, e, S = step2_eqs(L, R, X); return t, e
import random; random.seed(3)
pts = [(mp.mpf(random.uniform(0.1, 2)), mp.mpf(random.uniform(0.1, 2))) for _ in range(12)]
vals = [t19(*q) for q in pts]
print('symmetry check t19(r2,r3)-t19(r3,r2):', mp.nstr(t19(pts[0][0], pts[0][1])[0]-t19(pts[0][1], pts[0][0])[0], 3), ' S:', mp.nstr(t19(pts[0][0], pts[0][1])[1]-t19(pts[0][1], pts[0][0])[1], 3))
# fit t = (al + be s1 + ga s2)/(1 + be' s1 + ga' s2)
A = mp.matrix(5, 5); b = mp.matrix(5, 1)
for i in range(5):
    s1 = pts[i][0]+pts[i][1]; s2 = pts[i][0]*pts[i][1]; t = vals[i][0]
    A[i, 0], A[i, 1], A[i, 2], A[i, 3], A[i, 4] = 1, s1, s2, -t*s1, -t*s2; b[i] = t
c = mp.lu_solve(A, b)
err = max(abs((c[0]+c[1]*(q[0]+q[1])+c[2]*q[0]*q[1])/(1+c[3]*(q[0]+q[1])+c[4]*q[0]*q[1])-v[0]) for q, v in zip(pts[5:], vals[5:]))
print('t19 linear-fractional in (s1, s2): max misfit on 7 other points', mp.nstr(err, 3))
