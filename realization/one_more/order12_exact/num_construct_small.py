import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp; mp.mp.dps = 80
from fractions import Fraction as Fr
import exact_halves as H
H.set_field(lambda x: mp.mpf(x.numerator)/x.denominator if isinstance(x, Fr) else mp.mpf(x)); H.TOL = mp.mpf(10)**-30
from point1 import *
from construct import *
a0 = mp.mpf('0.5812831269209576648550754484440414294346')
P = [mp.mpf('0.0895712271087318984865815449557465952189')/a0, mp.mpf('1.0692547821613173417889331554415531475925')/a0, a0, mp.mpf('0.9072103354443564665068454917063468677298')/a0, mp.mpf('0.4491550041968610732082000184218617664891')]
def Fm(x): r = middle_residuals(*x); return [r[1], r[2], r[3], r[4], r[5]]
for it in range(5):
    f0 = Fm(P); Jm = mp.matrix(5, 5); h = mp.mpf(10)**-40
    for j in range(5):
        Y = list(P); Y[j] += h; fj = Fm(Y)
        for i in range(5): Jm[i, j] = (fj[i]-f0[i])/h
    dx = mp.lu_solve(Jm, mp.matrix(f0)); P = [P[i]-dx[i] for i in range(5)]
x11 = mp.mpf('0.40292728377486053'); r2 = mp.mpf('1.1734821706923197')
y = [mp.mpf('0.6642844967574544015310385817211936433859'), mp.mpf('0.7765503179002776756051423891015668129713')]
X = full_point(*P, x11); L = H.left_half(P[2]/3, X, x11)
def F2(z):
    R = H.right_half(r2, z[0], z[1], X); t, e, S = step2_eqs(L, R, X); return [t, e]
for it in range(6):
    f0 = F2(y); Jm = mp.matrix(2, 2); h = mp.mpf(10)**-40
    for j in range(2):
        Y = list(y); Y[j] += h; fj = F2(Y)
        for i in range(2): Jm[i, j] = (fj[i]-f0[i])/h
    dx = mp.lu_solve(Jm, mp.matrix(f0)); y = [y[i]-dx[i] for i in range(2)]
A, b, c, info = build(P, x11, P[2]/3, r2, y[0], y[1])
print('theta', mp.nstr(info['th'], 20))
St = {}
for l in open('../../../search/solutions/s19_p12_realization_small.txt'):
    w = l.split()
    if w[0] in 'ab': St[tuple(w[:-1])] = mp.mpf(w[-1])
dif = max(abs(A[int(k[1])-1][int(k[2])-1]-v) if k[0] == 'a' else abs(b[int(k[1])-1]-v) for k, v in St.items())
print('max difference from stored tableau', mp.nstr(dif, 3))
