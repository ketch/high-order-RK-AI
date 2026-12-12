"""Symbolic check of the 2x2 identities in the 9 p0 pole bound (round6 README, 'A smaller global pole bound')."""
import sympy as sp
L = sp.Matrix(2, 2, sp.symbols('l11 l12 l21 l22')); S = sp.Matrix(2, 2, sp.symbols('s11 s12 s21 s22'))
E = sp.Matrix(2, 2, sp.symbols('e11 e12 e21 e22')); F = sp.Matrix(2, 2, sp.symbols('f11 f12 f21 f22'))
x, b = S.trace(), (L*S).trace()
adj = L.adjugate()
assert sp.expand(b - L.trace()*x + (adj*S).trace()) == 0
assert sp.expand((adj*(E - L*F)).trace() - ((adj*E).trace() - L.det()*F.trace())) == 0
tau = (b*sp.eye(2) - x*L).det()
assert sp.expand(tau - (b*(b - L.trace()*x) + L.det()*x**2)) == 0
print('2x2 identities hold: b - tr(L)x = -tr(adj(L)S); tr(adj(L)(E-LF)) = tr(adj(L)E) - det(L)tr(F); tau = b(b-tr(L)x) + det(L)x^2')
