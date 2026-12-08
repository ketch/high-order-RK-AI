"""[N] Claims of the notes, Section 5 (steps 1 to 4), tested with the programs of this folder at the certified zero.   python3 notes_check.py"""
import sys
from halves import *
from start import start
X0, _, _ = start('../../one_more/order14_nonlinear2/methods/s25_p14_small.txt'); X = newton(system, [Q(v) for v in X0], 2, log=lambda s: None); f = lambda v: '%.12g' % (v.m/ONE)
def run(**kw): Y = list(X); [Y.__setitem__(NAMES.index(k), Y[NAMES.index(k)]+Q(v)) for k, v in kw.items()]; return Y, build(Y)
def b1of(Y): u, v = Y[12:14]; return Q(Fr(1, 2))+(1-2*u-2*v)/(12*u*v)
h = Fr(1, 10); root = []
for x6 in (0, Fr(1, 50), Fr(1, 9)):                                         # T_i (unscaled) = E_i + b_1 K_i ?  root b_1 of T_i
    P_ = []
    for du, dv in ((0, 0), (h, 0), (0, h), (-h, Fr(1, 7))): Y, (L, R, S) = run(x6=x6, r2=du, r3=dv); P_.append((b1of(Y), [t[0] for t in S['tr']]))
    for i in (0, 1): K = (P_[1][1][i]-P_[0][1][i])/(P_[1][0]-P_[0][0]); E = P_[0][1][i]-K*P_[0][0]; print('x6 + %-5s T_%d: deviation from E + b_1 K at two other points %s %s; -E/K = %s' % (x6, i+1, *(lg(abs((p[1][i]-E-K*p[0]).m)) for p in P_[2:]), f(-E/K))); root.append(-E/K)
print('E_1/K_1 - E_2/K_2 for x8 + 1/50 and x10 + 1/50 (step 1 gives an equation between x8 and x10):')
for k in ('x8', 'x10'):
    r = []
    for x6 in (0, Fr(1, 50)):
        P_ = [(b1of(Y), [t[0] for t in S['tr']]) for Y, (L, R, S) in (run(**{k: Fr(1, 50), 'x6': x6, 'r2': du}) for du in (0, h))]; q = [(P_[0][1][i]-(P_[1][1][i]-P_[0][1][i])/(P_[1][0]-P_[0][0])*P_[0][0])/((P_[1][1][i]-P_[0][1][i])/(P_[1][0]-P_[0][0])) for i in (0, 1)]; r.append(q[0]-q[1])
    print('  ', k, [f(v) for v in r])
for kw in (dict(), dict(x6=Fr(1, 50)), dict(x8=Fr(1, 50), r2=h)):
    out = []
    for th in (0, Fr(1, 3)): Y, (L, R, S) = run(theta=th, **kw); T = tree_equations(L, R, S); out.append([T[3+i]-(1-Y[8])*T[i] for i in range(3)]+T[:3])
    print('D_ij for theta and theta + 1/3 differ by', lg(max(abs((a-b).m) for a, b in zip(out[0][:3], out[1][:3]))), ' S_11 changes by', f(out[1][3]-out[0][3]), ' D_11 =', f(out[0][0]))
Y, (L, R, S) = run(theta=Fr(1, 3)); T = tree_equations(L, R, S); print('theta + 1/3 at the zero: S_ij =', [f(v) for v in T[:3]], ' det S =', lg(abs((T[0]*T[2]-T[1]*T[1]).m)), ' t_i(25):', [lg(abs(t[0].m)) for t in S['tr']])
