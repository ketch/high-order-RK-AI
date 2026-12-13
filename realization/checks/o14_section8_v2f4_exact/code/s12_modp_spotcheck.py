"""Step 12 (independent spot check modulo a prime, [M]): recompute, at random points (b, k, c) modulo p, the
partner as a nullspace vector of the FOUR chosen middle rows (plain Gaussian elimination, no cofactors), the
moments n, and rho_2, rho_3 from their defining formula; compare the ratio rho_2 / rho_3 (independent of the
scale of the nullspace vector) with r_2(b, c/k) / (k r_3(b, c/k)) from homog_1345.pkl: the quotient must be
one constant (r_2, r_3 come from primitive parts).  Also: at b = 6, rho_2 = rho_3 = 0.
Usage: python3 s12_modp_spotcheck.py"""
import pickle, random
from fractions import Fraction
from math import factorial as fa
import sympy as S
from v2lib import middle_matrix, b, k

P = 1000003
rng = random.Random(7)
h = pickle.load(open('homog_1345.pkl', 'rb'))
gm = S.Symbol('gamma')
r2e = S.sympify(h['r2'], locals={'gamma': gm}); r3e = S.sympify(h['r3'], locals={'gamma': gm})
r2 = lambda x, y: r2e.subs({b: x, gm: y})
r3 = lambda x, y: r3e.subs({b: x, gm: y})
M = middle_matrix()
R = (1, 3, 4, 5)


def md(x):
    x = S.Rational(x)          # exact sympy rational (never a float here)
    return int(x.p) % P * pow(int(x.q) % P, P - 2, P) % P


def nullvec(rows):
    A = [r[:] for r in rows]
    piv = []
    r = 0
    for col in range(5):
        pr = next((i for i in range(r, len(A)) if A[i][col]), None)
        if pr is None:
            continue
        A[r], A[pr] = A[pr], A[r]
        inv = pow(A[r][col], P - 2, P)
        A[r] = [x * inv % P for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][col]:
                f = A[i][col]
                A[i] = [(x - f * y) % P for x, y in zip(A[i], A[r])]
        piv.append(col)
        r += 1
    free = [cc for cc in range(5) if cc not in piv]
    assert len(free) == 1
    fcol = free[0]
    v = [0] * 5
    v[fcol] = 1
    for i, pc in enumerate(piv):
        v[pc] = (-A[i][fcol]) % P
    return v


def rhos(n, c):
    D = (6 * n[4] - 15 * c * n[3] + 10 * c * c * n[2]) % P
    A = (6 * n[5] - 15 * c * n[4] + 10 * c * c * n[3]) % P
    Bp = (4 * n[5] - 9 * c * n[4] + 5 * c * c * n[3]) % P
    H = [None] + [(n[j] * D - n[j - 1] * A) % P for j in range(1, 6)]
    return [(D * H[i + 2] - (c * D + Bp) * H[i + 1] + c * Bp * H[i]) % P for i in (1, 2, 3)]


ratios = []
for trial in range(20):
    b0 = 6 if trial == 0 else rng.randint(13, 10**4)
    k0, c0 = rng.randint(1, 10**4), rng.randint(1, 10**4)
    Mv = M.subs({b: b0, k: k0}).tolist()      # exact rationals
    rows = [[md(Mv[r][j]) for j in range(5)] for r in R]
    w = nullvec(rows)
    n = [sum(w[i] * fa(i + 1) * fa(j + 1) * pow(fa(i + j + 5), P - 2, P) for i in range(5)) % P for j in range(6)]
    p = rhos(n, c0)
    if b0 == 6:
        print('b = 6: rho_2, rho_3 =', p[1], p[2])
        assert p[1] == 0 and p[2] == 0
        continue
    gam = c0 * pow(k0, P - 2, P) % P
    lhs = p[1] * md(r3(S.Integer(b0), S.Rational(c0, k0))) * k0 % P
    rhs = (p[2] * md(r2(S.Integer(b0), S.Rational(c0, k0)))) % P
    ratios.append(lhs * pow(rhs, P - 2, P) % P)
# rho_2, rho_3 were stored up to (different) nonzero rational constants (primitive parts), so the ratio
# rho_2 k r_3 / (rho_3 r_2) must be one constant at all points
print('[M] random points modulo %d: ratio rho_2 k r_3 / (rho_3 r_2) takes %d distinct value(s) at %d points: %s'
      % (P, len(set(ratios)), len(ratios), sorted(set(ratios))))
assert len(set(ratios)) == 1
