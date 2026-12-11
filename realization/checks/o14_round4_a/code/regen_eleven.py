"""Regenerate the eleven generators of the common-quartic/common-quartic outer chart from their
definitions (independently of ChatGPT's tensors), and compare with the output of ChatGPT's
`a2_solver_input.py both 0 outer` (file given as argv[1]).

Definitions used (quoted from cgpt/order14-24/interior/README.md, Branch 3, and
interior/last_pair/README.md, "Three node sections" and "Two common-quartic ends"):
  B(a,b) = int_0^1 a(t) b(1-t) dt  (so B(t^i, t'^j) = i! j!/(i+j+1)!)
  f = (t-G) q,  q = t + q2 t^2 + q3 t^3 + q4 t^4     (left shape, q1 = 1)
  g = (t'-H) r, r = t' + r2 t'^2 + r3 t'^3 + r4 t'^4 (right shape, r1 = 1; ChatGPT calls r_i g_i)
  eight central forms: B(op f, g) for op in L, Lx, LJ, Lx^2, LxJ, J^2, xJ^2, J^3 with L = x - w,
  J = integration from 0;
  left tail  B(J^2 q, (t'-(1-w)) g) = 0;  right tail B((t-w) f, J^2 r) = 0;  u q4 r4 - 1 = 0.
"""
import sys
import sympy as sp

t, w, G, H, u = sp.symbols('t w G H u')
q2, q3, q4, g2, g3, g4 = sp.symbols('q2 q3 q4 g2 g3 g4')
V = (q2, q3, q4, g2, g3, g4, w, G, H, u)

def J(a):
    return sp.integrate(a, (t, 0, t))

def B(a, b):
    # a, b polynomials in t (b in its own variable t' written as t)
    return sp.expand(sp.integrate(sp.expand(a * b.subs(t, 1 - t)), (t, 0, 1)))

q = t + q2*t**2 + q3*t**3 + q4*t**4
r = t + g2*t**2 + g3*t**3 + g4*t**4
f = sp.expand((t - G) * q)
g = sp.expand((t - H) * r)
L = lambda a: sp.expand((t - w) * a)
ops = [lambda a: L(a), lambda a: L(t*a), lambda a: L(J(a)), lambda a: L(t*t*a), lambda a: L(t*J(a)),
       lambda a: J(J(a)), lambda a: sp.expand(t*J(J(a))), lambda a: J(J(J(a)))]
mine = [B(op(f), g) for op in ops]
mine.append(B(J(J(q)), sp.expand((t - (1 - w)) * g)))
mine.append(B(L(f), J(J(r))))
mine.append(u*q4*g4 - 1)

lines = open(sys.argv[1]).read().split('\n')
assert lines[0].strip() == ','.join(map(str, V)), lines[0]
theirs = [sp.sympify(s.rstrip(',').replace('^', '**')) for s in lines[2:] if s.strip()]
assert len(theirs) == 11, len(theirs)
ok = True
for k, (a, b) in enumerate(zip(mine, theirs)):
    pa, pb = sp.Poly(a, *V), sp.Poly(b, *V)
    # proportional?
    ma, mb = pa.terms()[0], dict(pb.terms())
    lead = pa.LM(); ca = pa.coeff_monomial(lead); cb = pb.coeff_monomial(lead)
    ratio = sp.Rational(cb) / sp.Rational(ca) if ca != 0 else None
    same = ratio is not None and ratio != 0 and (pb - pa * ratio).is_zero
    ok &= same
    print('generator %2d: %s, ratio theirs/mine = %s, terms %d' % (k + 1, 'proportional' if same else 'DIFFERENT', ratio, len(pb.terms())))
print('ALL ELEVEN PROPORTIONAL' if ok else 'MISMATCH')
