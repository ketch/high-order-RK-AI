"""Step 1 of claim (c): on the common-quartic chart the left quartic cut Q_L = det M vanishes.
M is the 4x4 matrix of round3.md built from F(x) = f(t)/t and m_i = S(J^2 t^(i+1)),
S(h) = B(h, (s-(1-w)) g).  We check the polynomial identity  M v = (combination of
psi0 = S(J^2 f) and psi9 = S(J^2 q)) with v = (q1,q2,q3,1), so det M * 1 = det M lies in
the ideal (psi0, psi9) by Cramer's rule, where psi0 = -(form7 - w*form6)."""
import sympy as sp
from forms import *

m = sp.symbols('m0:5')
qq, rr, f, g = shapes()
a = [f.get(i + 1, 0) for i in range(5)]          # F(x) = sum a_i x^i, a4 = q4
a4 = a[4]
b = -sum(a[i] * m[i + 1] for i in range(4))
d = -a4 * sum(a[i] * m[i + 2] for i in range(3)) - a[3] * b
M = sp.Matrix([[m[0], m[1], m[2], a4 * m[3]],
               [m[1], m[2], m[3], a4 * m[4]],
               [m[2], m[3], m[4], b],
               [a4 * m[3], a4 * m[4], b, d]])
v = sp.Matrix([q[0], q[1], q[2], 1])
psi0 = sum(a[i] * m[i] for i in range(5))
psi9 = sum(q[i] * m[i] for i in range(4))
Mv = (M * v).applyfunc(sp.expand)
# reduce each entry modulo (psi0, psi9) by a Groebner basis in the m variables (linear)
Gb = sp.groebner([sp.expand(psi0), sp.expand(psi9)], *m, *q, G, order='lex')
ok = all(Gb.reduce(e)[1] == 0 for e in Mv)
print('[X] M v lies in (psi0, psi9) entrywise:', ok)
# moments in terms of the actual shapes: m_i = S(J^2 t^(i+1)) and the identities psi0 = -(B(tJ^2f,g) - w B(J^2 f,g)), psi9 = ninth form
S = lambda h: B(h, pmul(lin(1 - w), g))
mm = [S(J(J({i + 1: 1}))) for i in range(5)]
sub = dict(zip(m, mm))
cf = central_forms(f, g)
print('[X] psi0 = -(form7 - w form6):', sp.expand(psi0.subs(sub) + (cf[6] - w * cf[5])) == 0)
print('[X] psi9 = ninth form       :', sp.expand(psi9.subs(sub) - B(J(J(qq)), pmul(lin(1 - w), g))) == 0)
# negative control: a perturbed v (q3 -> q3+1) does not give an identity
v2 = sp.Matrix([q[0], q[1], q[2] + 1, 1])
print('[X] control, perturbed vector gives identity:', all(Gb.reduce(e)[1] == 0 for e in (M * v2).applyfunc(sp.expand)))
