"""High-precision values and existence certificate for one method of the families.
Adapted from checks/one_more_order12_nonlinear/certify.py (same two Krawczyk tests and nonvanishing tests); changes: the input is a list of
parameters, c_2/a is a free rational number, and c_8 = a/2 is allowed (NOTES.md, Section 6).  Uses ball.py and halves.py of that folder.
usage: refine.py OUT c11 r2 c2/a a x6 x8 x9 x10 r3 h6     (c11, r2, c2/a exact rationals such as 12/100; the others starting values)"""
import sys, time, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../checks/one_more_order12_nonlinear'))
from fractions import Fraction as Fr
from halves import *
T0 = time.time(); unit = lambda e: ONE//10**e
NZ = []
def need(name, x):                                                          # certified nonzero
    x = val(x); ok = not x.has0(); NZ.append((x.mag()-2*x.r, name)); assert ok, 'not certified nonzero: '+name
out = sys.argv[1]; c11, r2, al2 = map(Fr, sys.argv[2:5]); a0, x60, x80, x90, x100, r30, h60 = map(Fr, sys.argv[5:12]); x11 = Q(c11)
assert not os.path.exists(out), 'output file exists'
print('fixed: c_11 = %s, r_2 = h_2/d = %s, c_2/a = %s' % (c11, r2, al2))
# starting values of d, h8, rho, sigma from the functional phi(g) = int g(1-t) f_5(t) dt (NOTES.md, Section 2)
F0 = left_functionals(*[Q(v) for v in (a0, x60, x80, x90, x100)], x11); f5 = F0['f5']; phi = lambda g: pair(g, f5); mono = lambda k: [Q(0)]*k+[Q(1)]
p = [None]+[phi(mono(k+1))*Fr(1, k*(k+1)) for k in range(1, 6)]; d0 = p[4]/p[3]; ka = p[1]*d0/p[2]-1; yy = Q(1-c11); h80 = d0*(d0-yy)/((d0-yy)-ka*yy); rho0 = -(1+ka)/d0
q_, q2_, qd_ = qq(d0); g_ = lambda f: phi(sh(f, yy)); sig0 = -g_(mul(qd_, [Q(1), rho0]))/g_(q2_)
x = [v.mid() for v in [Q(a0), Q(x60), Q(x80), Q(x90), Q(x100), d0, h80, rho0, sig0]]
F1 = lambda v: linear_system(v, x11)
x = newton(F1, x, 6)
print('Step 1: 9 equations for (a, c_6, c_8, c_9, c_10, d, h_8, rho, sigma)')
X = krawczyk(F1, x, unit(60)); X = krawczyk(F1, x, unit(220))
a, x6, x8, x9, x10, d_, h8, rho, sig = X
# ---------- left half ----------
c2 = a*al2; need('c_2', c2); L = left_half(c2, X, x11); F = L.F; q, q2, qd = qq(a)
for n_, v in (('a', a), ('c_6', x6), ('c_6-a', x6-a), ('c_6-a/2', x6-a*Fr(1, 2)), ('c_8', x8), ('c_8-c_6', x8-x6), ('c_8-a', x8-a), 
              ('nu_9(l)', F['e'][2]), ('nu_11(f_5)', ap(L.nu11, F['f5']))): need(n_, v)
assert not (F['n10'][0].has0() and F['n10'][1].has0()); NZ.append((max(v.mag()-2*v.r for v in F['n10']), 'nu_10(f_1) or nu_10(f_2)'))
for i, v in enumerate(L.zeta): need('left normalization of stage %d' % (i+6), v)
for i in range(6, 11): assert all(L.ann[-1][1][j].m == 0 == L.ann[-1][1][j].r for j in (1, 2, 3, 5)) and all(r[1][j].m == 0 == r[1][j].r for r in L.ann[4:] for j in (1, 2, 3, 5))
def det3(M): return sum((M[0][i]*(M[1][(i+1) % 3]*M[2][(i+2) % 3]-M[1][(i+2) % 3]*M[2][(i+1) % 3]) for i in range(3)), Q(0))
cL = [ev(tL, v) for v in L.c]
need('det[t, ct, cL(c)] on stages 5, 7, 8', det3([[L.t[i] for i in (4, 6, 7)], [L.c[i]*L.t[i] for i in (4, 6, 7)], [cL[i] for i in (4, 6, 7)]]))
# ---------- step 2 ----------
def F2(v):
    R = right_half(Q(r2), v[0], v[1], X); return nonlinear(L, R, v[2])
# starting value of theta: linear equation for u = theta/(1-theta)
S = join(L, right_half(Q(r2), Q(r30), Q(h60), X)); e_, t_ = S['eta'], S['tr']
s0 = sum((S['b1'][j]*L.t[j]*L.t[j] for j in WL), Q(0))+sum((t_[i]*t_[i]/e_[i] for i in range(8) if i not in (3, 4)), Q(0))
k_ = t_[4]*t_[4]/e_[4]+s0; u_ = -(k_*e_[3]+t_[3]*t_[3])/(t_[4]*t_[4]/e_[4]*e_[3]-k_*e_[4]-2*t_[3]*t_[4]); y = [Q(r30), Q(h60), (u_/(1+u_)).mid()]
y = newton(F2, y, 9)
print('Step 2: 3 equations t_19 = sum b t^2 = sum b c t^2 = 0 for (r_3, h_6, theta)')
Y = krawczyk(F2, y, unit(60)); Y = krawczyk(F2, y, unit(150))
r3, h6, theta = Y; R = right_half(Q(r2), r3, h6, X); S = join(L, R); h7 = R.c[6]; q, q2, qd = qq(d_)
al, be = Q(r2), r3
for n_, v in (('d', d_), ('h_2/d', al), ('1-2h_2/d', 1-2*al), ('(h_3-h_2)/d', be-al), ('h_3/d', be), ('1-h_2/d', 1-al), ('1-h_3/d', 1-be), ('g(h_2/d,h_3/d)', R.g), ('h_6', h6), ('h_6-d', h6-d_),
              ('h_7-h_6', h7-h6), ('nu_7((s-h_6)qq\')', ap(R.ann[4][2], sh(qd, h6))), ('nu_8(q^2)', ap(R.ann[5][2], q2)), ('1-theta', 1-theta)): need(n_, v)
for i, v in enumerate(R.zeta): need('right normalization of stage %d' % (i+6), v)
row = lambda M, v: [sum((e*f for e, f in zip(r, v)), Q(0)) for r in M]
hh = R.c; m = [u-v*v*Fr(1, 2) for u, v in zip(row(R.A, hh), hh)]; q5 = [u-v*Fr(1, 5) for u, v in zip(row(R.A, [powers(v, 4)[4] for v in hh]), [powers(v, 5)[5] for v in hh])]
solve([[powers(hh[i], 3)[k]*m[i] for k in range(4)]+[q5[i]] for i in range(1, 6)], [[Q(0)]]*5); print('F_5 of the right half has dimension >= 5 (regular 5 x 5 matrix)')
for i in range(11):
    for j in range(8): need('c_%d - c_%d' % (i+1, 19-j), L.c[i]-S['y'][j])
# ---------- tableau ----------
N = 19; z = Q(0); At = [[z]*N for _ in range(N)]; bt = S['b1']+[Q(1)]*8; eta = [Q(1)]*11+S['eta'][::-1]; nodes = L.c+S['y'][::-1]
for i in range(11): At[i][:i] = L.A[i]
Z = [1, 2, 3, 5]; V = S['V']; rhs = [[None]*8 for _ in range(7)]; AZ = []
for i in range(8):
    rA = [sum((S['rho'][i][k]*L.A[k][j] for k in range(j+1, 11)), z) for j in range(11)]; A2 = [R.A[j][i] if j > i else z for j in range(8)]; AZ.append([-rA[j] for j in Z])
    for k in range(6):
        mon = [z]*(k+1)+[Q(Fr(1, k+1))]
        rhs[k][i] = pair(S['f'][i], mon)-sum((rA[j]*powers(L.c[j], k)[k] for j in range(11)), z)-sum((A2[j]*powers(S['y'][j], k)[k]*S['eta'][j] for j in range(8)), z)-sum((AZ[i][e]*powers(L.c[j], k)[k] for e, j in enumerate(Z)), z)
    rhs[6][i] = -sum((rA[j]*L.t[j] for j in WL), z)-sum((A2[j]*S['tr'][j] for j in range(8)), z)
    for j in range(8): At[18-i][18-j] = A2[j]
G = solve(V, rhs)
for i in range(8):
    for e, j in enumerate(Z): At[18-i][j] = AZ[i][e]
    for e, j in enumerate(WL): At[18-i][j] = G[e][i]
p4, p5 = 15, 14                                                              # stages 4, 5 of the right half = stages 16, 15
At[p4] = [u-theta/(1-theta)*v for u, v in zip(At[p4], At[p5])]; At[p5] = [v/(1-theta) for v in At[p5]]
for r in At: r[p5] = (1-theta)*r[p5]+theta*r[p4]
e5 = eta[p5]/(1-theta); eta[p4] = eta[p4]-theta*e5; eta[p5] = e5
for i in range(11, 19): need('eta_%d' % (i+1), eta[i])
At = [[At[i][j]*eta[j]/eta[i] if j < i else At[i][j] for j in range(N)] for i in range(N)]; bt = [v*e for v, e in zip(bt, eta)]
assert all(At[i][j].m == 0 == At[i][j].r for i in range(N) for j in range(i, N) if (i, j) != (p5, p4)) and At[p5][p4].has0()
At[p5][p4] = z
NZ.sort(); print('%d numbers certified nonzero; the smallest:' % len(NZ), ', '.join('%s %s' % (n_, lg(v)) for v, n_ in NZ[:5]))
print('largest radius of a coefficient: A %s, b %s' % (lg(max(v.r for r in At for v in r)), lg(max(v.r for v in bt))))
print('sum |b_i| %s' % lg(sum(v.mag() for v in bt))); print('nodes', ' '.join('%.6f' % (v.m/ONE) for v in nodes)); print('max |a_ij| %s, max |b_i| %s' % (lg(max(v.mag() for r in At for v in r)), lg(max(v.mag() for v in bt))))
eq = [(i+1, j+1) for i in range(N) for j in range(i) if (nodes[i]-nodes[j]).has0()]; print('pairs of nodes not certified different:', eq)
# ---------- sanity test (not part of the proof): all rooted trees with the enclosures ----------
trees = []
def forests(m, top):
    if m == 0: yield 1, [Q(1)]*N, 0, True; return
    for i in range(top, -1, -1):
        o, g, v, leaf, cat = trees[i]
        if o <= m:
            for gg, w, nl, ct in forests(m-o, i): yield gg*g, [s*t for s, t in zip(v, w)], nl+(not leaf), ct and cat
bad = [0, 0]; tot = [0, 0]; big = 0; bad13 = 0; n13 = 0
for o in range(1, 14):
    new = []
    for gg, w, nl, ct in forests(o-1, len(trees)-1):
        cat = ct and nl <= 1; g = gg*o; e = sum((s*t for s, t in zip(bt, w)), Q(0))*g-1
        if o == 13:
            n13 += 1; bad13 += not e.has0()
            if n13 == 1000: break
            continue
        tot[cat] += 1; bad[cat] += not e.has0(); big = max(big, e.mag())
        if o < 13: new.append((o, g, [sum((At[i][j]*w[j] for j in range(i)), z) for i in range(N)], o == 1, cat))
    trees += new
print('sanity test, orders 1..12: %d trees; residuals excluding 0: %d of %d caterpillars, %d of %d other trees; largest |residual| bound %s; order 13: %d of the first %d exclude 0' % (sum(tot), bad[1], tot[1], bad[0], tot[0], lg(big), bad13, n13))
assert bad == [0, 0] and sum(tot) == 7813
if True:
    def dec(v, D=110): n = (v.m*10**D+ONE//2) >> P; s = str(abs(n)).rjust(D+1, '0'); return ('-' if n < 0 else '')+s[:-D]+'.'+s[-D:]
    with open(out, 'x') as f:
        f.write('# explicit Runge-Kutta method with 19 stages and order 12 (all rooted trees); decimals within 1e-109 of the exact method (refine.py)\n# fixed parameters: c_11 = %s, r_2 = %s, c_2/a = %s\n' % (c11, r2, al2))
        for i in range(N):
            for j in range(i): f.write('a %d %d %s\n' % (i+1, j+1, dec(At[i][j])))
        for j in range(N): f.write('b %d %s\n' % (j+1, dec(bt[j])))
print('time %.0f s' % (time.time()-T0))
