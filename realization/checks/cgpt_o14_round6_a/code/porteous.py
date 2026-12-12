"""Own check of the Porteous classes and coefficients in degrees.md, and of the arithmetic of both pole bounds."""
import sympy as sp
a, b = sp.symbols('a b')
def h(k, roots):  # complete homogeneous symmetric polynomial
    return sp.expand(sum(sp.prod(c) for c in __import__('itertools').combinations_with_replacement(roots, k)))
# rank <= 3 for columns O(-a)^3 + O(-b) into trivial rank 6: c_3(F - E) = [1/c(E)]_3, c(E) = (1-a)^3 (1-b)
A = h(3, [a, a, a, b]); B = h(4, [b, b, a])
series = lambda E, k: sp.expand(sp.series(1/sp.prod([1 - r*sp.Symbol('e') for r in E]), sp.Symbol('e'), 0, k+1).removeO().coeff(sp.Symbol('e'), k))
assert sp.expand(A - series([a, a, a, b], 3)) == 0 and sp.expand(B - series([b, b, a], 4)) == 0
assert A == sp.expand(10*a**3 + 6*a**2*b + 3*a*b**2 + b**3) and B == sp.expand(5*b**4 + 4*a*b**3 + 3*a**2*b**2 + 2*a**3*b + a**4)
cf = lambda e: sp.Poly(sp.expand(e), a, b).coeff_monomial(a**3*b**5)
print('coefficients a^3 b^5 in aAB, bAB:', cf(a*A*B), cf(b*A*B))
d = 12; df, du = cf(a*A*B)*d, cf(b*A*B)*d
print('deg f, deg u <=', df, du, ' trace zeros <=', 3*(4*df + 2*du))
# 9 p0 bound with round-four degrees
p0 = 2*1062 + 522
print('p0 =', p0, ' 9 p0 =', 9*p0, ' IIb:', 9*(2*24789 + 18633))
for st, dH, dU in [('Ib', 2409, 2501), ('IIa', 2341, 2433)]:
    for name, tb in [('12600', 12600), ('9p0', 9*p0), ('round5 26(2df+dz)', 26*p0)]:
        R = tb + 54*max(dU, dH + 90) + 90*53
        print(st, name, 'residual bound', R, 'sufficient fibres', R//54 + 1)
