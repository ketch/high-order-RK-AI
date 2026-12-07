"""Symbolic check of the polynomial steps of Lemma 2 in realization/growth/PROOF.md (sympy, exact over Q).

For a row r put nu_j(r) = r D^j z/j!.  The relations used are, for r orthogonal to F_{k+1} and 1 <= j <= k,
  nu_j(rA) = nu_{j+1}(r),   nu_j(r(D-c)) = (j+1) nu_{j+1}(r) - c nu_j(r).
Everything is rederived from these two relations with k = 5, the smallest value allowed.
Run: python3 algebra.py
"""
import sympy as sp
J = sp.symbols('j')
xi, c, th, la, lp, mu, x, y, w = sp.symbols('xi c theta lam lamp mu x y w')
k = 5

# Step 3.  a_2 is a free nonzero scale; a_j from (j+1-th) a_j = xi a_{j-1}, 2 <= j <= k.
s = sp.symbols('s')
a = {2: s}
a[1] = (3 - th)*a[2]/xi
for j in range(3, k+1):
    a[j] = xi*a[j-1]/(j+1-th)
nu2 = {j: a[j-1] for j in range(2, k+2)}                    # nu_j(r_2), j >= 2
nu3 = {j+1: la*nu2[j] for j in range(2, k+1)}               # nu_{j+1}(r_3) = lam nu_j(r_2); known for index >= 3
eqs = []
for j in range(3, k+1):                                     # both nu_j(r_3) and nu_{j+1}(r_3) known: j >= 3
    e = (j+1)*nu3[j+1] - c*nu3[j] - lp*nu2[j] - mu*a[j]
    e = sp.cancel(e*(j+1-th)/a[j-1])
    claimed = (la*(j+1) - la*c/xi*(j-th) - lp)*(j+1-th) - mu*xi
    assert sp.simplify(e - claimed) == 0
    eqs.append(sp.expand(e))
print('relation (4) rederived for j =', list(range(3, k+1)))
# linear in (lam, lam*c/xi =: g, lamp, mu xi =: m); solve the three equations j = 3, 4, 5
g, m = sp.symbols('g m')
lin = [(la*(j+1) - g*(j-th) - lp)*(j+1-th) - m for j in (3, 4, 5)]
sol = sp.solve(lin, [g, lp, m], dict=True)
assert len(sol) == 1
assert [sp.simplify(sol[0][v] - t) for v, t in ((g, la), (lp, la*(1+th)), (m, 0))] == [0, 0, 0]
M = sp.Matrix([[sp.diff(e, v) for v in (g, lp, m)] for e in lin])
print('Step 3: unique solution c = xi, lamp = lam(1+theta), mu = 0; determinant', sp.factor(M.det()))

# only j = 3, 4 (k = 4) does not suffice
sol4 = sp.solve(lin[:2], [lp, m], dict=True)
print('with j = 3, 4 only, g = lam c/xi stays free: m =', sp.factor(sol4[0][m]))

# Step 4.
f = sp.factorial
v1 = lambda j: xi**(j+2)/f(j+2)
v2 = lambda j: xi**(j+1)/f(j+1)
v3 = lambda j: xi**j/f(j)
for j in range(1, 12):
    assert sp.simplify(v2(j+1) - v1(j)) == 0 and sp.simplify(v3(j+1) - v2(j)) == 0
    assert sp.simplify((j+1)*v2(j+1) - xi*v2(j) + v1(j)) == 0       # r_2(D-xi) = -r_1
    assert sp.simplify((j+1)*v3(j+1) - xi*v3(j)) == 0               # r_3 D = xi r_3
print('Step 4: moments (5) satisfy all relations, including j = 1')

# Step 5.
lin = []
for j in range(2, k+1):
    e = (j+1)*la*v3(j) - c*la*v3(j-1) - x*v3(j) - y*v2(j) - w*v1(j)
    e = sp.expand(sp.simplify(e*f(j+2)/xi**(j-1)))
    claimed = (la*xi*(j+1) - la*c*j - x*xi)*(j+1)*(j+2) - y*xi**2*(j+2) - w*xi**3
    assert sp.expand(e - claimed) == 0
    lin.append(e)
sol = sp.solve(lin, [c, x, y, w], dict=True)
assert len(sol) == 1 and sp.simplify(sol[0][c]-xi) == 0 and sp.simplify(sol[0][x]-la) == 0 and sol[0][y] == 0 and sol[0][w] == 0
det = sp.Matrix([[sp.diff(e, v) for v in (c, x, y, w)] for e in lin]).det()
print('Step 5: unique solution c = xi, x = lam, y = w = 0; determinant', sp.factor(det))
# lam = 0 forces x = y = w = 0
s0 = sp.solve([e.subs(la, 0) for e in lin], [x, y, w], dict=True)
assert s0 == [{x: 0, y: 0, w: 0}]
# Remarks on k = 4.  (a) nu_1(r_2) = (2-theta) a_1/xi (relation j = 1 for r_2) extends (4) to j = 2.
a1 = (3-th)*s/xi; n1 = (2-th)*a1/xi
e = 3*la*a1 - c*la*n1 - lp*a1 - mu*s                       # relation j = 2 for r_3; s = a_2
assert sp.simplify(e*xi/s - ((la*3 - la*c/xi*(2-th) - lp)*(3-th) - mu*xi)) == 0
# (b) (6) with j = 2, 3, 4 only leaves c free.
s4 = sp.solve(lin[:3], [x, y, w], dict=True); assert len(s4) == 1
print('k = 4: (4) also holds for j = 2; (6) with j = 2,3,4 leaves c free:', {str(v): sp.factor(t) for v, t in s4[0].items()})
# Count in Section 5
for p in range(11, 41):
    q = p//2; d = lambda k: 2*k-5
    if p % 2 == 0: assert q-1 >= 5 and (q+1)+d(q)+d(q-1) == 5*q-11
    else: assert q >= 5 and (q+1)+d(q)+1+d(q) == 5*q-8 == (q+1)+d(q)+(2*q-4)
    for k in range(5, q): assert k <= p-5 and 2*k <= p-1
print('bounds:', {p: (5*(p//2)-11 if p % 2 == 0 else 5*(p//2)-8) for p in range(11, 21)})
print('all assertions passed')
