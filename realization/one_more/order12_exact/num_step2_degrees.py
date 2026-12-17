import sys, subprocess
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from fractions import Fraction as Fr
mp.mp.dps = 80
import exact_halves as H
H.set_field(lambda x: mp.mpf(x.numerator)/x.denominator if isinstance(x, Fr) else mp.mpf(x)); H.TOL = mp.mpf(10)**-50
f = sys.argv[1]
out = subprocess.run([sys.executable, 'startvals.py', f], capture_output=True, text=True, cwd=os.path.dirname(os.path.abspath(__file__))).stdout.split('\n')
V = {}
for l in out:
    w = l.split()
    if len(w) == 2: V[w[0]] = mp.mpf(w[1])
    if w and w[0] == 'c11': x11 = mp.mpf(Fr(w[1]).numerator)/Fr(w[1]).denominator; r2 = mp.mpf(Fr(w[-1]).numerator)/Fr(w[-1]).denominator
X = [V[k] for k in ('a', 'x6', 'x8', 'x9', 'x10', 'd', 'h8', 'rho', 'sig')]
# refine X by Newton (numerical Jacobian) to 80 digits
def F1(x): return H.linear_system(x, x11)
for it in range(4):
    f0 = F1(X); Jm = mp.matrix(9, 9); h = mp.mpf(10)**-40
    for j in range(9):
        Y = list(X); Y[j] += h; fj = F1(Y)
        for i in range(9): Jm[i, j] = (fj[i]-f0[i])/h
    dx = mp.lu_solve(Jm, mp.matrix(f0)); X = [X[i]-dx[i] for i in range(9)]
print('linear residual', mp.nstr(max(abs(v) for v in F1(X)), 3))
L = H.left_half(X[0]/3, X, x11)
y = 1-X[5]
def G(r2v, r3v, h6v):
    R = H.right_half(r2v, r3v, h6v, X); S = H.join(L, R)
    t, s0, s1 = H.nonlinear(L, R, mp.mpf(0), S)   # th = 0: S0, S1 without mixing
    return t, s1-y*s0
print('at stored (th irrelevant):', [mp.nstr(v, 3) for v in G(r2, V['r3'], V['h6'])])
def ratdeg(g, x0):
    pts = [x0+mp.mpf(k)/7 for k in range(1, 60)]
    vals = [g(p) for p in pts]
    for tot in range(0, 40):
        for n in range(0, tot+1):
            m = tot-n; k = m+n+1   # unknowns: m+1 numerator, n denominator (monic)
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
    return None
for name, idx in ():
    print(name, 'deg in r2', ratdeg(lambda z: G(z, V['r3'], V['h6'])[idx], r2),
          'in r3', ratdeg(lambda z: G(r2, z, V['h6'])[idx], V['r3']), 'in h6', ratdeg(lambda z: G(r2, V['r3'], z)[idx], V['h6']))
def r3_of(r2v, h6v):
    xs = [mp.mpf(3)/10, mp.mpf(45)/100, mp.mpf(7)/10]; gs = [G(r2v, x, h6v)[0] for x in xs]
    # t = (p r + q)/(r + s):  p r + q - t s = t r
    A = mp.matrix([[x, 1, -g] for x, g in zip(xs, gs)]); b = mp.matrix([g*x for x, g in zip(xs, gs)])
    p_, q, s_ = mp.lu_solve(A, b)
    return -q/p_
print('r3 recovered at stored:', mp.nstr(r3_of(r2, V['h6'])-V['r3'], 3))
comp = lambda r2v, h6v: G(r2v, r3_of(r2v, h6v), h6v)[1]
print('composite deg in r2:', ratdeg(lambda z: comp(z, V['h6']), r2), ' in h6:', ratdeg(lambda z: comp(r2, z), V['h6']))
def ratfit(g, x0, m, n):
    pts = [x0+mp.mpf(k)/7 for k in range(1, m+n+2)]; vals = [g(p) for p in pts]; k = m+n+1
    A = mp.matrix(k, k); b = mp.matrix(k, 1)
    for i in range(k):
        x = pts[i]
        for j in range(m+1): A[i, j] = x**j
        for j in range(n): A[i, m+1+j] = -vals[i]*x**j
        b[i] = vals[i]*x**n
    c = mp.lu_solve(A, b)
    return [c[j] for j in range(m+1)], [c[m+1+j] for j in range(n)]+[mp.mpf(1)]
for h6v in (V['h6'], V['h6']+mp.mpf(1)/10):
    N, D = ratfit(lambda z: comp(z, h6v), r2, 4, 4)
    print('h6 =', mp.nstr(h6v, 8), 'numerator roots in r2:', [mp.nstr(r, 10) for r in mp.polyroots(N[::-1], maxsteps=200, extraprec=200)])
    print('      denominator roots:', [mp.nstr(r, 10) for r in mp.polyroots(D[::-1], maxsteps=200, extraprec=200)])
    print('      r3 at stored r2:', mp.nstr(r3_of(r2, h6v), 10), 'r2 stored', mp.nstr(r2, 10))
print('--- eliminate r2 instead')
def r2_of(r3v, h6v):
    xs = [mp.mpf(3)/10, mp.mpf(45)/100, mp.mpf(7)/10]; gs = [G(x, r3v, h6v)[0] for x in xs]
    A = mp.matrix([[x, 1, -g] for x, g in zip(xs, gs)]); b = mp.matrix([g*x for x, g in zip(xs, gs)])
    p_, q, s_ = mp.lu_solve(A, b); return -q/p_
comp2 = lambda r3v, h6v: G(r2_of(r3v, h6v), r3v, h6v)[1]
print('r2 recovered:', mp.nstr(r2_of(V['r3'], V['h6'])-r2, 3))
dg = ratdeg(lambda z: comp2(z, V['h6']), V['r3']); print('composite deg in r3:', dg)
N, D = ratfit(lambda z: comp2(z, V['h6']), V['r3'], *dg)
print(' numerator roots in r3:', [mp.nstr(r, 10) for r in mp.polyroots(N[::-1], maxsteps=200, extraprec=200)], 'stored r3', mp.nstr(V['r3'], 10))
for rr in mp.polyroots(N[::-1], maxsteps=200, extraprec=200):
    if abs(mp.im(rr)) < 1e-20: print('   at r3 =', mp.nstr(rr, 8), 'r2 =', mp.nstr(r2_of(mp.re(rr), V['h6']), 10))
print(' denominator roots in r3:', [mp.nstr(r, 10) for r in mp.polyroots(D[::-1], maxsteps=200, extraprec=200)])
print('composite deg in h6:', ratdeg(lambda z: comp2(V['r3'], z), V['h6']))
