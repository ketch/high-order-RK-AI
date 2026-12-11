"""Check A: counterexample to the single-prime test as stated in realization/zhang_review/GENERAL.md, Section 1.3.
System: f = x^2 - q x = 0 with guard x != 0, q = 7.  (a) modulo q with the guard: x^2 = 0 forces x = 0, which the guard
excludes, so the guarded system is empty over the algebraic closure of F_q.  (b) the top-degree part x^2 has no nonzero
zero.  Yet x = q is a solution over Q.  With the guard written as z x - 1 = 0, (b) fails: (x, z) = (0, 1) is a common
zero of the top-degree parts x^2 and z x.  Usage: python3 transfer_counterexample.py"""
import sympy as sp
x, z = sp.symbols('x z'); q = 7
f = x**2 - q*x
print('solutions over Q:', sp.solve(f, x), '-> x = 7 satisfies the guard x != 0')
print('mod 7: f =', sp.Poly(f, x, modulus=q).as_expr(), '-> only root x = 0 (guard fails): (a) holds')
print('top-degree part of f:', sp.Poly(f, x).terms()[0], '-> only zero x = 0: (b) holds')
tops = [x**2, z*x]
print('with guard z*x - 1: top parts', tops, 'at (x,z) = (0,1):', [t.subs({x: 0, z: 1}) for t in tops], '-> (b) fails')
