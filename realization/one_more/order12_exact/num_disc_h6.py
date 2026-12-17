import sys
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from fractions import Fraction as Fr
mp.mp.dps = 60
import exact_halves as H
H.set_field(lambda x: mp.mpf(x.numerator)/x.denominator if isinstance(x, Fr) else mp.mpf(x)); H.TOL = mp.mpf(10)**-40
A = [[Fr(0)]*19 for _ in range(19)]
for l in open('../../../search/solutions/s19_p12_realization_balanced.txt'):
    w = l.split()
    if w and w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = Fr(w[3])
c = [mp.mpf(sum(r).numerator)/sum(r).denominator for r in A]
h = [1-c[18-i] for i in range(8)]
a = c[4]; d = h[4]; x11s = c[10]
X0 = [a, c[5], c[7], c[8], c[9], d, h[7], ((d-h[5])/h[6]-1)/h[5], mp.mpf(0)]
f0 = H.linear_system(X0, x11s)[8]; X0[8] = mp.mpf(1); f1 = H.linear_system(X0, x11s)[8]; X0[8] = -f0/(f1-f0)
X = X0
for it in range(6):
    f = H.linear_system(X, x11s); J = mp.matrix(9, 9); hh = mp.mpf(10)**-25
    for j in range(9):
        Y = list(X); Y[j] += hh; fj = H.linear_system(Y, x11s)
        for i in range(9): J[i, j] = (fj[i]-f[i])/hh
    dx = mp.lu_solve(J, mp.matrix(f)); X = [X[i]-dx[i] for i in range(9)]
# middle point -> new x11 = 1/10 via point1 formulas
from point1 import full_point
v6, v8, v9, v10 = X[1]/X[0], X[2]/X[0], X[3]/X[0], X[4]/X[0]
x11 = mp.mpf(1)/10
def full(x11):
    a_ = X[0]; F = H.left_functionals(a_, X[1], X[2], X[3], X[4], x11); f5 = F['f5']; q, q2, qd = H.qq(X[5]); JF = H.J(f5)
    F2 = H.sh(f5, x11); sq2 = [0]+q2; sqd = [0]+qd
    h8 = H.pair(sq2, F2)/H.pair(q2, F2); rho = -H.pair(qd, JF)/H.pair(sqd, JF); sig = -(H.pair(qd, F2)+rho*H.pair(sqd, F2))/H.pair(q2, F2)
    return [a_, X[1], X[2], X[3], X[4], X[5], h8, rho, sig]
XX = full(x11)
print('linear residual at x11 = 1/10:', mp.nstr(max(abs(v) for v in H.linear_system(XX, x11)), 3))
L = H.left_half(mp.mpf(1)/4, XX, x11)
def G(r2, r3, h6):
    R = H.right_half(r2, r3, h6, XX); S = H.join(L, R); t, s0, s1 = H.nonlinear(L, R, mp.mpf(0), S); return t, s1-(1-XX[5])*s0
def disc_at(h6):
    pts = [(mp.mpf(1)/3, mp.mpf(2)/5), (mp.mpf(3)/10, mp.mpf(7)/10), (mp.mpf(13)/10, mp.mpf(1)/5), (mp.mpf(2)/7, mp.mpf(5)/7), (mp.mpf(4)/9, mp.mpf(8)/9)]
    M = mp.matrix(5, 5); bb = mp.matrix(5, 1)
    for i, (r2, r3) in enumerate(pts):
        t = G(r2, r3, h6)[0]; s1, s2 = r2+r3, r2*r3
        M[i, 0], M[i, 1], M[i, 2], M[i, 3], M[i, 4] = -1, -s1, -s2, t*s1, t*s2; bb[i] = -t
    cc = mp.lu_solve(M, bb); al = -cc[0]/cc[1]; be = -cc[2]/cc[1]
    rows = []; 
    for r2 in [mp.mpf(k)/7 for k in range(1, 7)]:
        r3 = (al-r2)/(1-be*r2); s2 = r2*r3; v = G(r2, r3, h6)[1]
        rows.append([-1, -s2, -s2**2, v*s2, v*s2**2, v])
    Mm = mp.matrix([r[:5] for r in rows]); bm = mp.matrix([-r[5] for r in rows])
    sol = mp.lu_solve(Mm[:5, :], bm[:5]) if False else mp.lu_solve(mp.matrix([r[:5] for r in rows[:5]]), mp.matrix([-r[5] for r in rows[:5]]))
    N0, N1, N2 = sol[0], sol[1], sol[2]
    return (N1**2-4*N2*N0)/N2**2
pts = [mp.mpf('0.6131')+mp.mpf(k)*mp.mpf('0.02137') for k in range(1, 30)]
vals = [disc_at(p) for p in pts]
def ratdeg(pts, vals):
    for tot in range(0, 24):
        for n in range(0, tot+1):
            m = tot-n; k = m+n+1
            if k+6 > len(pts): continue
            Am = mp.matrix(k, k); b = mp.matrix(k, 1)
            for i in range(k):
                x = pts[i]
                for j in range(m+1): Am[i, j] = x**j
                for j in range(n): Am[i, m+1+j] = -vals[i]*x**j
                b[i] = vals[i]*x**n
            try: cfs = mp.lu_solve(Am, b)
            except ZeroDivisionError: continue
            ok = all(abs(sum(cfs[j]*pts[i]**j for j in range(m+1))/(pts[i]**n+sum(cfs[m+1+j]*pts[i]**j for j in range(n)))-vals[i]) < mp.mpf(10)**-25*(1+abs(vals[i])) for i in range(k, len(pts)))
            if ok: return m, n, cfs
    return None
r = ratdeg(pts, vals)
print('disc/N2^2 as a function of h6: numerator, denominator degrees', r[:2] if r else None)
