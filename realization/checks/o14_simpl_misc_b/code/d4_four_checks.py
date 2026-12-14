"""Claim 3(c): exact sub-claims of the shorter d_4 = 4 route of realization/checks/o14_qi_A_a/NOTES.md Section 2.5.
Own code (sympy, exact over Q). Notation: q = t(t-1)(5t^2-5t+1) (d_4 = 4 opening, unit scale), V = <Jq, (t-y)q>,
v0 = Jq, J = integral from 0, K = end polynomial (K'(0) = 1).
usage: python3 d4_four_checks.py
"""
import itertools
import sympy as sp

t, y, w, a, b, u = sp.symbols('t y w a b u')
s_ = sp.symbols('s_')
def J(f):
    return sp.expand(sp.integrate(f.subs(t, s_), (s_, 0, t)))
def coeffs(polys, deg=8):
    return sp.Matrix([[sp.expand(p).coeff(t, j) for p in polys] for j in range(1, deg + 1)])
K = t - 27*t**2 + 225*t**3 - 825*t**4 + 1485*t**5 - 1287*t**6 + 429*t**7
q = sp.expand(t*(t - 1)*(5*t**2 - 5*t + 1))
v0 = J(q)
assert sp.factor(v0 - t**2*(t - 1)**2*(2*t - 1)/2) == 0
print('v0 = Jq =', sp.factor(v0))

# (1) dim(V + JV + tV) = 5 for y not in {0, 1}
Vg = [J(q), sp.expand((t - y)*q)]
big = Vg + [J(f) for f in Vg] + [sp.expand(t*f) for f in Vg]
M = coeffs(big, 8)
minors = [M.extract(list(r), list(c)).det() for c in itertools.combinations(range(6), 5)
          for r in itertools.combinations(range(8), 5)]
g5 = sp.factor(sp.gcd_list([sp.expand(m) for m in minors if m != 0]))
r6 = [sp.expand(M.extract(list(r), list(range(6))).det()) for r in itertools.combinations(range(8), 6)]
print('(1) rank of V+JV+tV: all 6x6 minors zero:', all(m == 0 for m in r6), '; gcd of 5x5 minors =', g5)

# (2) A2: (t-w)v0, t(t-w)v0, (t-w)Jv0, J^2 v0 have rank 4 for all w, and all lie in t^2 P (so K is not in their span)
A2 = [sp.expand((t - w)*v0), sp.expand(t*(t - w)*v0), sp.expand((t - w)*J(v0)), J(J(v0))]
M2 = coeffs(A2, 9)
g4 = sp.factor(sp.gcd_list([sp.expand(M2.extract(list(r), list(range(4))).det())
                            for r in itertools.combinations(range(9), 4)]))
print('(2) A2: gcd of 4x4 minors =', g4, '; lowest t-power coefficients:',
      [sp.expand(p).coeff(t, 1) for p in A2], [sp.expand(p).coeff(t, 0) for p in A2])

# (3) A1: Jv0, tJv0, J^2v0, (t-a)(t-b)v0: rank <= 3 iff {a, b} = {0, 1}
A1 = [J(v0), sp.expand(t*J(v0)), J(J(v0)), sp.expand((t - a)*(t - b)*v0)]
M1 = coeffs(A1, 9)
m4 = [sp.expand(M1.extract(list(r), list(range(4))).det()) for r in itertools.combinations(range(9), 4)]
m4 = [m for m in m4 if m != 0]
G = sp.groebner(m4, a, b, order='lex')
sols = sp.solve(list(G), [a, b], dict=True)
print('(3) A1: Groebner basis of the 4x4 minors in (a, b):', list(G), '; solutions:', sols)

# (4) U = <Jv0, (t-1)v0> (stage 12 with node 1 after the exchange): dim(U + tU + JU) = 4 and its annihilator in V_7
#     contains f'(0), f'(1), f''(1), independent on V_7 (so equal to it)
U = [J(v0), sp.expand((t - 1)*v0)]
UU = U + [sp.expand(t*f) for f in U] + [J(f) for f in U]
rk = coeffs(UU, 7).rank()
funcs = {"f'(0)": lambda f: sp.diff(f, t).subs(t, 0), "f'(1)": lambda f: sp.diff(f, t).subs(t, 1),
         "f''(1)": lambda f: sp.diff(f, t, 2).subs(t, 1)}
kills = {n: all(sp.simplify(F(f)) == 0 for f in UU) for n, F in funcs.items()}
basis7 = [t**j for j in range(1, 8)]
indep = sp.Matrix([[F(e) for e in basis7] for F in funcs.values()]).rank()
print("(4) dim(U+tU+JU) =", rk, '; killed by', kills, '; rank of the three functionals on V_7 =', indep)
print("    on K: f'(0) =", sp.diff(K, t).subs(t, 0), ", f'(1) =", sp.diff(K, t).subs(t, 1),
      ", f''(1) =", sp.diff(K, t, 2).subs(t, 1))

# (5) M_6(11) = Ann<v0, tv0, Jv0> in V_6 is <ev_1, f'(1), f'(0)>
W = [v0, sp.expand(t*v0), J(v0)]
f6 = {'f(1)': lambda f: f.subs(t, 1), "f'(1)": lambda f: sp.diff(f, t).subs(t, 1), "f'(0)": lambda f: sp.diff(f, t).subs(t, 0)}
print('(5) dim<v0,tv0,Jv0> =', coeffs(W, 6).rank(), '; killed by', {n: all(F(f) == 0 for f in W) for n, F in f6.items()},
      '; rank of the three on V_6 =', sp.Matrix([[F(t**j) for j in range(1, 7)] for F in f6.values()]).rank())

# (6) sigma = r(C-1): for N = ga f''(1) + be f'(1) + de f'(0), N((t-1)f) = 2 ga f'(1) + be f(1) - de f'(0)
ga, be, de = sp.symbols('ga be de')
F = sum(sp.Symbol(f'c{j}')*t**j for j in range(1, 7))
N = lambda h: ga*sp.diff(h, t, 2).subs(t, 1) + be*sp.diff(h, t).subs(t, 1) + de*sp.diff(h, t).subs(t, 0)
lhs = sp.expand(N((t - 1)*F)); rhs = sp.expand(2*ga*sp.diff(F, t).subs(t, 1) + be*F.subs(t, 1) - de*sp.diff(F, t).subs(t, 0))
print('(6) sigma identity:', sp.simplify(lhs - rhs) == 0)

# (7) the final step: (j+1)(j+2)(1+(1-u)j) - (1-u)(j-2)(j-3)(j-4) = p + q(j+2) + t(j+1)(j+2) for j = 2, 3, 4
p_, q_, tt = sp.symbols('p q tt')
jj = sp.symbols('j')
eqs = [((j + 1)*(j + 2)*(1 + (1 - u)*j)) - (p_ + q_*(j + 2) + tt*(j + 1)*(j + 2)) for j in (2, 3, 4)]
sol = sp.solve(eqs, [p_, q_, tt], dict=True)[0]
print('(7) solution of the moment equations j = 2, 3, 4:', {k: sp.factor(v) for k, v in sol.items()})
assert sp.simplify(sol[q_] + 60*(1 - u)) == 0
print('    q = -60(1-u): nonzero for u != 1')
