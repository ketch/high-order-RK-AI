"""Solve the triangular linear Groebner basis printed by Singular (logs/ctrl_p6_fixv2_Q.out) and check the resulting
rational 5-stage tableau exactly (fractions) against all rooted trees through order 6 (own trees, my_ms.py); also order 7."""
import re
import sympy as sp
from my_ms import trees_through, gamma_of, order_of
L = [l.split('=', 1)[1] for l in open('logs/ctrl_p6_fixv2_Q.out') if re.match(r'G\[\d+\]=', l)]
syms = {}
eqs = [sp.sympify(e, locals=syms) for e in L]
sol = sp.solve(eqs, dict=True)
assert len(sol) == 1, sol
sol = sol[0]
s = 5
A = [[sp.Integer(0)] * s for _ in range(s)]
for i in range(s):
    for j in range(i + 1):
        nm = sp.Symbol('a%d%d' % (i + 1, j + 1))
        A[i][j] = sol.get(nm, sp.Integer(0)) if nm in sol else sp.Integer(0)
b = [sol[sp.Symbol('b%d' % (i + 1))] for i in range(s)]
print('A =', A); print('b =', b)
cache = {}
def Phi(t):
    if t not in cache:
        v = [sp.Integer(1)] * s
        for u in t:
            w = Phi(u)
            v = [v[i] * sum(A[i][j] * w[j] for j in range(s)) for i in range(s)]
        cache[t] = v
    return cache[t]
bad = {}
for t in trees_through(7):
    r = sum(b[i] * Phi(t)[i] for i in range(s)) - sp.Rational(1, gamma_of(t))
    if r != 0:
        bad[order_of(t)] = bad.get(order_of(t), 0) + 1
print('trees with nonzero residual, by order:', bad)
