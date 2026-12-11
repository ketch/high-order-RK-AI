"""A short exact certificate that Lemma I fails for a space W (sympy, over Q).
usage: python3 certificate.py BASISFILE c
Finds functionals l, h on V_(k+1) (vectors of values on t^1..t^(k+1)) with, for all w in W:
  l(Jw) = 0, l((t-c)w) = 0          (l in L_c)
  h(w) = 0, h(tw) = 0, h(Jw) = l(w)  (h in E_c, Sh = Rl: h in N_c, and Rh = 0)
and h != 0 on W1 = Q_1(W). Then R is not injective on N_c, so Lemma I fails.
Also prints W as the kernel in V_k of integer functionals (values on t^1..t^k).
"""
import sys, ast
import sympy as sp

W = [list(map(sp.Integer, r)) for r in ast.literal_eval(open(sys.argv[1]).read())]
c = sp.Rational(sys.argv[2])
x = len(W); D = len(W[0]); k = D - 1
def J(v): return [sp.Integer(0)] + [v[m] / (m + 2) for m in range(D - 1)]
def t(v): return [sp.Integer(0)] + [v[m] for m in range(D - 1)]
dot = lambda a, v: sum(ai * vi for ai, vi in zip(a, v))
Wm = sp.Matrix(W)
ann = sp.Matrix([r[:k] for r in W]).nullspace()
print('k = %d, x = %d; W = kernel in V_k of the functionals (values on t^1..t^%d):' % (k, x, k))
for a in ann:
    from math import gcd, lcm
    from functools import reduce
    a = a * reduce(lcm, [int(sp.fraction(z)[1]) for z in a], 1); g = reduce(gcd, [abs(int(z)) for z in a], 0); print('   ', [int(z / g) for z in a])
# unknowns: l (D values), h (D values)
L = sp.symbols('l1:%d' % (D + 1)); H = sp.symbols('h1:%d' % (D + 1))
eqs = []
for w in W:
    Jw, tw = J(w), t(w)
    eqs.append(dot(L, Jw)); eqs.append(dot(L, tw) - c * dot(L, w))
    eqs.append(dot(H, w)); eqs.append(dot(H, tw)); eqs.append(dot(H, Jw) - dot(L, w))
# require h != 0 on W1: h(Jw_x) = 1 for some basis element; try each
Q1 = W + [J(w) for w in W] + [t(w) for w in W]
for i in range(x):
    sol = sp.solve(eqs + [dot(H, J(W[i])) - 1], list(L) + list(H), dict=True)
    if sol:
        s = sol[0]
        free = [v for v in list(L) + list(H) if v not in s]
        s0 = {v: 0 for v in free}
        lv = [sp.nsimplify(s.get(v, v).subs(s0)) for v in L]; hv = [sp.nsimplify(s.get(v, v).subs(s0)) for v in H]
        print('c =', c)
        print('l =', lv)
        print('h =', hv)
        ok = all(dot(lv, J(w)) == 0 and dot(lv, t(w)) - c * dot(lv, w) == 0 and dot(hv, w) == 0 and dot(hv, t(w)) == 0
                 and dot(hv, J(w)) - dot(lv, w) == 0 for w in W)
        print('all identities hold:', ok, '; h(J w_%d) = %s (so h != 0 on W1)' % (i + 1, dot(hv, J(W[i]))))
        print('l restricted to W (values on the basis):', [dot(lv, w) for w in W])
        break
else:
    print('no certificate at c =', c)
