import sys
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from fractions import Fraction as Fr
mp.mp.dps = 80
import exact_halves as H
H.set_field(lambda x: mp.mpf(x.numerator)/x.denominator if isinstance(x, Fr) else mp.mpf(x)); H.TOL = mp.mpf(10)**-50
from point1 import *
a0 = mp.mpf('0.5812831269209576648550754484440414294346')
P = [mp.mpf('0.0895712271087318984865815449557465952189')/a0, mp.mpf('1.0692547821613173417889331554415531475925')/a0, a0, mp.mpf('0.9072103354443564665068454917063468677298')/a0, mp.mpf('0.4491550041968610732082000184218617664891')]
# refine the middle point by Newton (5 equations: E2, E3 and two of the three pairings + third check)
def Fm(x): r = middle_residuals(*x); return [r[1], r[2], r[3], r[4], r[5]]
for it in range(5):
    f0 = Fm(P); Jm = mp.matrix(5, 5); h = mp.mpf(10)**-40
    for j in range(5):
        Y = list(P); Y[j] += h; fj = Fm(Y)
        for i in range(5): Jm[i, j] = (fj[i]-f0[i])/h
    dx = mp.lu_solve(Jm, mp.matrix(f0)); P = [P[i]-dx[i] for i in range(5)]
print('middle residuals', [mp.nstr(r, 3) for r in middle_residuals(*P)])
r2s, r3s, h6s = mp.mpf('1.1734821706923197'), mp.mpf('0.6642844967574544015310385817211936433859'), mp.mpf('0.7765503179002776756051423891015668129713')
def G(x11, r2v, r3v, h6v):
    X = full_point(*P, x11); L = H.left_half(X[0]/3, X, x11); R = H.right_half(r2v, r3v, h6v, X); S = H.join(L, R)
    t, s0, s1 = H.nonlinear(L, R, mp.mpf(0), S); return t, s1-(1-X[5])*s0
x0 = mp.mpf('0.40292728377486053')
print('at stored:', [mp.nstr(v, 3) for v in G(x0, r2s, r3s, h6s)])
def ratdeg(g, x0):
    pts = [x0+mp.mpf(k)/7 for k in range(1, 60)]
    vals = [g(p) for p in pts]
    for tot in range(0, 40):
        for n in range(0, tot+1):
            m = tot-n; k = m+n+1
            A = mp.matrix(k, k); b = mp.matrix(k, 1)
            for i in range(k):
                x = pts[i]
                for j in range(m+1): A[i, j] = x**j
                for j in range(n): A[i, m+1+j] = -vals[i]*x**j
                b[i] = vals[i]*x**n
            try: c = mp.lu_solve(A, b)
            except ZeroDivisionError: continue
            ok = True
            for i in range(k, k+8):
                x = pts[i]; N = sum(c[j]*x**j for j in range(m+1)); D = x**n+sum(c[m+1+j]*x**j for j in range(n))
                if abs(N/D-vals[i]) > mp.mpf(10)**-40*(1+abs(vals[i])): ok = False; break
            if ok: return (m, n)
for idx, nm in ((0, 't19'), (1, 'S1-yS0')):
    print(nm, 'degree in x11:', ratdeg(lambda z: G(z, r2s, r3s, h6s)[idx], x0))
