"""Section 1c of CONNECTIONS.md at (p,s) = (5,5): is it the functional on t^2 that has to leave the moment curve?
Keep the functionals on 1, t, t^2 equal to 1, c = A1, c^2 and free those on t^3 and t^4.  Every caterpillar word of order 5 except C^4 is still
prescribed (C^3 1 = C^2 A 1 is the word M_2 M_0, and A C^3 1 is M_0 M_2 M_0).  Result: no five-stage solution, so lambda_2 = c^2 already forces s >= 6.
run: python3 -B free_t2.py"""
import sympy as sp, numpy as np
from itertools import product
from scipy.optimize import least_squares
from solve_cat import resjac

R = sp.Rational
t, a, d, c2, c5 = sp.symbols('t a d c2 c5')


def I(f): return sp.integrate(sp.expand(f), (t, 0, 1))
def J(f): return sp.integrate(sp.expand(f), (t, 0, t))


# 0. which caterpillar words occur among the M-words of weight <= 5 that use only M_0, M_1, M_2?
def cat(w):
    """(k1,...,kr) -> word C^k1 A C^k2 ... A C^kr 1; the last letter gives A1 = C1 = c, written '1'"""
    s = 'A'.join('C' * k for k in w)
    return s[:-1] + '1' if s else ''


pres = {cat(w) for r in range(1, 6) for w in product(range(3), repeat=r) if sum(w) + r <= 5}
names, lev = [], ['']
for k in range(5):
    names += lev
    lev = ['1'] if k == 0 else [z + w for w in lev for z in 'AC']      # same order as solve_cat.resjac
assert len(names) == 16 and set(names) - pres == {'CCC1'}
print('prescribed: all 16 caterpillar words except', set(names) - pres)


# 1. path identities (Zhang's windows of length two); neither uses C^4
def window(beta, e):
    P, Q = beta(J(J(e))), beta((t - d) * (t - a) * e)
    Jn, L = beta(J((t - a) * e)), beta((t - d) * J(e))
    return sp.factor(P * Q - Jn * L)


w24, w35 = window(lambda f: I(J(f)), t), window(I, J(t))
print('window stages 2-4:', w24, '| window stages 3-5:', w35, '(a = first node, d = last node)')
assert all(sp.simplify(w / (a * (d - 1))).is_number for w in (w24, w35))
# So c2(c4-1) = 0 and c3(c5-1) = 0.  c2 != 0 (tall tree) gives c4 = 1.  c5 = 1 would contradict b(C-I)A^3 1 = -1/120.
# Hence c5 != 1 and c3 = 0: the nodes are (0, c2, 0, 1, c5).

# 2. bA lives on stages 1-4, so bA.c(c-1)(c-c2) = 0 fixes c2
s2 = sp.solve(I(J(t * (t - 1) * (t - c2))), c2)
print('c2 =', s2)
assert s2 == [R(2, 5)]
beta4 = I(J(t * (t - R(2, 5)))) / R(3, 5)          # (bA)_4
u4 = I(J(t * J(t))) / beta4                        # (Ac)_4, since c3 = 0 and (Ac)_2 = 0
print('(bA)_4 =', beta4, ' (Ac)_4 =', u4)

# 3. two expressions for b_4(1-c5): from b.c(c-2/5)(c-c5) and from b.c(c-c5)(Ac)
e1 = I(t * (t - R(2, 5)) * (t - c5)) / R(3, 5)
e2 = I(t * (t - c5) * J(t)) / u4
s5 = sp.solve(e1 - e2, c5)
print('b_4(1-c5) =', sp.expand(e1), '=', sp.expand(e2), '=> c5 =', s5)
assert s5 == [1]
print('contradiction with c5 != 1: no five-stage solution when the functional on t^2 is c^2')

# 4. numerical control
keep = [i for i in range(16) if names[i] != 'CCC1']
rng = np.random.default_rng(1)
good, best, N = 0, np.inf, 200
for _ in range(N):
    c = np.concatenate([[0], rng.uniform(0, 1, 4)])
    A = np.tril(rng.normal(0, .5, (5, 5)), -1)
    A[:, 0] += c - A.sum(1)
    A[0, 0] = 0
    x0 = np.concatenate([A[np.tril_indices(5, -1)], rng.dirichlet(np.ones(5))])
    r = least_squares(lambda x: resjac(x, 5, 5, False)[0][keep], x0, jac=lambda x: resjac(x, 5, 5)[1][keep], method='lm', max_nfev=600)
    m, big = np.abs(r.fun).max(), np.abs(r.x).max() > 100
    if not big: best = min(best, m)
    good += m < 1e-11 and not big
print(f'numerical control: {good} of {N} starts solve the 15 conditions; best residual with coefficients < 100: {best:.1e}')
