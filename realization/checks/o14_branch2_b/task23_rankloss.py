"""Rank loss of Q_2(v): the two second-difference equations of last_pair/README.md and a check that
shapes obeying the README recurrence have rank five (exact, generic parameters)."""
import sympy as sp
from common import Q2cols, tolist
m, n, o, h, v, r, s, t = sp.symbols('m n o h v r s t')
V = [m, n, o, h, v]
q = [sp.Rational(i * (i + 1)) * V[i] / ((5 - i) * V[i - 1]) for i in range(1, 5)]
d1 = sp.factor(sp.together(q[0] - 2 * q[1] + q[2])); d2 = sp.factor(sp.together(q[1] - 2 * q[2] + q[3]))
print('second differences:', d1, '|', d2)
print('match README:', sp.expand(sp.fraction(d1)[0]) in (sp.expand(n**2*o - 8*m*o**2 + 12*m*n*h), -sp.expand(n**2*o - 8*m*o**2 + 12*m*n*h), sp.expand(3*(n**2*o - 8*m*o**2 + 12*m*n*h)), sp.expand(-3*(n**2*o - 8*m*o**2 + 12*m*n*h))),
      sp.factor(sp.fraction(d1)[0]), sp.factor(sp.fraction(d2)[0]))
# shapes from the recurrence F_{i+1} = (5-i)(1+(i-1) r)/(2 i (i+1)) F_i, scaled by s: rank of Q_2
F = [sp.Integer(1)]
for i in range(1, 5):
    F.append(sp.expand((5 - i) * (1 + (i - 1) * r) / (2 * i * (i + 1)) * F[-1]))
f = sum(F[i] * s**i * t**(i + 1) for i in range(5))
A = sp.Matrix([tolist(c, t, 1, 7) for c in Q2cols(f, t)]).T
print('rank of Q_2 for the recurrence shapes (generic r, s):', A.rank(simplify=True))
vals = dict(zip(V, [F[i] * s**i for i in range(5)]))
print('second differences vanish on them:', sp.simplify(sp.fraction(d1)[0].subs(vals)) == 0, sp.simplify(sp.fraction(d2)[0].subs(vals)) == 0)
