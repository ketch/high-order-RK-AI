"""Self pairs of type A with a = 0 (both ends have the same v0, the right end being the reflection of the left):
the six quadrics  B(h, J v) = 0,  h in J Q_2(v) = <Jv, tJv, t^2 Jv, J^2 v, tJ^2 v, J^3 v>,  B(f,g) = int_0^1 f(t) g(1-t) dt,
for v = v1 t + ... + v5 t^5.  Writes msolve input files (integer coefficients, fully expanded, no parentheses) and
checks the mod-31 point of ../order15_27c (v0 = 5t+14t^2+10t^3+5t^4+18t^5) as a positive control.
usage: python3 selfpair.py OUTDIR"""
import sys, os, sympy as sp
v = sp.symbols('v1:6'); t = sp.Symbol('t'); s = sp.Symbol('s')
V = sum(v[i] * t**(i + 1) for i in range(5))
J = lambda f: sp.integrate(f.subs(t, s), (s, 0, t))
B = lambda f, g: sp.expand(sp.integrate(sp.expand(f * g.subs(t, 1 - t)), (t, 0, 1)))
o = J(V)
H = [o, t * o, t**2 * o, J(o), t * J(o), J(J(o))]
Q = [B(h, o) for h in H]
P = []
for qq in Q:
    num, den = sp.fraction(sp.together(qq)); P.append(sp.Poly(sp.expand(num), *v))
def writems(fn, polys, char=0, extra_vars=()):
    vars_ = [str(x) for x in v] + list(extra_vars)
    lines = [','.join(vars_), str(char)]
    body = [str(p.as_expr()).replace('**', '^').replace(' ', '') for p in polys]
    for b in body: assert '(' not in b and ')' not in b, b
    open(fn, 'w').write('\n'.join(lines) + '\n' + ',\n'.join(body) + '\n')
if __name__ == '__main__':
    out = sys.argv[1]; os.makedirs(out, exist_ok=True)
    pt = [5, 14, 10, 5, 18]
    print('mod 31 at the point of order15_27c:', [int(p.eval(dict(zip(v, pt)))) % 31 if True else 0 for p in P])
    for p in P: print(p.as_expr())
    import pickle; pickle.dump([str(p.as_expr()) for p in P], open(os.path.join(out, 'selfpair_polys.pkl'), 'wb'))
