"""Exact construction on the branch v8 = 1/2 (NOTES.md Section 3): K12 = Q(v6), a in K12, v9 and v10 the two roots
of one quadratic over K12 (field K24 = K12(w)), d in K12; then the left and right halves and all nine linear-problem
equations checked exactly in K24.  Saves the data in half_exact.pkl."""
import pickle, flint, sys, time
from fractions import Fraction as Fr
from math import factorial
from half_flint import *
import fields
from fields import NF, T2
import exact_halves as H
T0 = time.time()
exec(open('half_tower.py').read().split("print('disc of the v9-quadratic")[0].replace("print(", "(lambda *x, **k: None)("))
print('K12, a, q9 ready', time.time()-T0, flush=True)
delta = q9[1]*q9[1]-4*q9[2]*q9[0]
T2.delta = delta; T2.base = lambda x: x if isinstance(x, NF) else NF.const(x)
H.set_field(fields.t2_conv)
w = T2(NF.const(0), NF.const(1))
V6 = T2(th); A_ = T2(aK)
V9 = (T2(-q9[1])+w)/T2(2*q9[2]); V10 = (T2(-q9[1])-w)/T2(2*q9[2])
# E3 at (v6, v9, a, v10) and at (v6, v10, a, v9)
E3m, rem3 = strip(B['E3'], [3])
def ev5(f, vals):
    r = T2.const(0)
    for mon, cf in f.terms():
        t = T2.const(Fr(int(cf.p), int(cf.q)))
        for x, k in zip(vals, mon):
            if int(k): t = t*x**int(k)
        r = r+t
    return r
print('E3(v6, v9, a, v10) == 0:', ev5(E3m, [V6, V9, A_, V10, T2.const(0)]) == 0, '; swapped:', ev5(E3m, [V6, V10, A_, V9, T2.const(0)]) == 0, flush=True)
# d from lam2, lam3 (they involve v6, a only)
L2 = ev5(lam[2], [V6, T2.const(0), A_, T2.const(0), T2.const(0)]); L3 = ev5(lam[3], [V6, T2.const(0), A_, T2.const(0), T2.const(0)])
D_ = 2*L3/(3*L2)
print('d in K12:', D_.u1 == 0, time.time()-T0, flush=True)
X11 = T2.const(Fr(sys.argv[1]) if len(sys.argv) > 1 else Fr(1, 10))
F = H.left_functionals(A_, A_*V6, A_/2, A_*V9, A_*V10, X11)
print('E1, E2, E3 (halves.py form) zero:', [x == 0 for x in F['E']], time.time()-T0, flush=True)
f5 = F['f5']; q, q2, qd = H.qq(D_); JF = H.J(f5)
print('pairings q^2, s q^2, J q^2 against JF zero:', [H.pair(wv, JF) == 0 for wv in (q2, [H.Q(0)]+q2, H.J(q2))], flush=True)
F2 = H.sh(f5, X11); sq2 = [H.Q(0)]+q2; sqd = [H.Q(0)]+qd
h8 = H.pair(sq2, F2)/H.pair(q2, F2); rho = -H.pair(qd, JF)/H.pair(sqd, JF); sig = -(H.pair(qd, F2)+rho*H.pair(sqd, F2))/H.pair(q2, F2)
X = [A_, A_*V6, A_/2, A_*V9, A_*V10, D_, h8, rho, sig]
print('all nine linear-problem equations zero:', all(x == 0 for x in H.linear_system(X, X11)), time.time()-T0, flush=True)
pickle.dump(dict(h12=[str(c) for c in NF.m.coeffs()], a=[str(c) for c in aK.v.coeffs()], q9=[[str(c) for c in x.v.coeffs()] for x in q9],
                 X=[(str(x.u0.v), str(x.u1.v)) for x in X], x11=str(sys.argv[1] if len(sys.argv) > 1 else '1/10')), open('half_exact.pkl', 'wb'))
