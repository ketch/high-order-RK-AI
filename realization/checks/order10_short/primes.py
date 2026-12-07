"""Primes p > 10 at which a final system has a solution, and the solutions with all nodes in F_p.   Run: python3 primes.py"""
from sympy import *
from systems import gen, I01, J, a, b, c, d, t
import itertools
y, e, p, r, s, q = symbols('y e p r s q')
N = lambda C_, D_: I01(expand((1 - t)**2*(t - D_)**2*t**2*(t - C_)**2)); E = lambda C_, D_: I01(expand((1 - t)**2*(t - D_)**2*J(t**2*(t - C_)**2)))
cand = {}
# Case 1(i): norm of (b-a)N - 2E.  Work in y: zeros of h = 21y^4-14y^2+1.  Ordered assignments of (a,b;c,c') form 3 Galois orbits: b=-a (c'=-c), c=-a (c'=-b), c'=-a (c=-b)
h = lambda x: 21*x**4 - 14*x**2 + 1; H = lambda u, v: cancel((h(u) - h(v))/(u - v)/(u + v))               # u, v zeros with v != +-u
x1, x2 = symbols('x1 x2'); T = lambda x: (x + 1)/2
cases = {"b=1-a": (x1, -x1, x2, -x2), "c=1-a": (x1, x2, -x1, -x2), "c'=1-a": (x1, x2, -x2, -x1)}
for nm, (A_, B_, C_, D_) in cases.items():
    f = numer(together((T(B_) - T(A_))*N(T(C_), T(D_)) - 2*E(T(C_), T(D_))))
    n = resultant(resultant(f, numer(together(H(x1, x2))), x2), h(x1), x1); n = abs(Integer(n)); cand[nm] = factorint(n); print('Case 1(i),', nm, ': norm', cand[nm], flush=True); assert n != 0
F = 63*e**6 + 42*e**5 - 21*e**4 - 12*e**3 + 5*e**2 + 2*e + 1
M = Matrix([[7*e**2 + 14*e + 3, 35*e**2 + 14*e + 7], [21*e**2 + 18*e + 9, 21*e**2 + 42*e + 9]]); R = Matrix([7*e**2 + 6*e + 3, 9*e**2 + 18*e + 5]); de = M.det(); sol = -M.adjugate()*R
Ep = 35*p**2*e**2 - 10*p**2*e + 5*p**2 + 10*p*e**2 + 10*p*e + 5*e**2 + 1
w = resultant(expand(de*p**2 - sol[0]*p + sol[1]), Ep, p); w = abs(Integer(resultant(w, F, e))); print('Case 3: resultant', factorint(w), flush=True)
PR = {'PP': sorted({P for x in cand.values() for P in x if P > 10} | {13, 43, 47, 73, 139, 5591}), 'PZ': [P for P in factorint(w) if P > 10], 'ZZ': [11, 13]}
def points(eqs, P):
    """all F_P-points with c != 0, c' != 1 by lexicographic Groebner basis modulo P"""
    V = [a, b, c, d]; V = [x for x in V if any(h_.has(x) for h_ in eqs)]; z = Symbol('z')
    if any(Poly(x, *V).degree() >= 0 and any(fraction(co)[1] % P == 0 for co in Poly(x, *V).coeffs()) for x in eqs): return None
    G = groebner(eqs + [1 - z*c*(1 - d)], z, *V, order='grevlex', modulus=P)
    if G.exprs == [1]: return []
    if not G.is_zero_dimensional: return 'positive dimension'
    G = G.fglm('lex'); pts = [{}]
    for v in reversed(V):
        new = []
        for pt in pts:
            g_ = [Poly(x.subs(pt), v, modulus=P) for x in G.exprs if x.free_symbols <= set(pt) | {v} and x.has(v)]
            k = g_[0]
            for x in g_[1:]: k = gcd(k, x)
            for f_, _ in k.factor_list()[1]:
                if f_.degree() == 1: new.append({**pt, v: int(-f_.all_coeffs()[1]*pow(int(f_.all_coeffs()[0]), -1, P)) % P})
        pts = new
    return len(G.exprs), [str(x) for x in G.exprs[-1:]], pts
if __name__ == '__main__':
    for k, L in PR.items():
        eqs = gen(*k)
        for P in L:
            if P < 10**7: print(k, P, points(eqs, P), flush=True)
