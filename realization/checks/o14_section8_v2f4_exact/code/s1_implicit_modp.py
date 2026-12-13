"""Step 1 (exploration, modulo a prime): dimensions of the spaces of forms of degree d in n1..n6 that vanish
on the moment variety W of the II-beta state (README Sec. 3):
   n_1 = nu,  n_{j+1} = X n_j + lam N7(j)  (j = 1..5),   E12 = 120 N(J^2 q) = 0.
E12 is linear in (nu, lam): E12 = nu*alpha + lam*beta; points of W: (nu, lam) = (beta, -alpha).
Usage: python s1_implicit_modp.py P DMAX"""
import sys, random, itertools
import flint
import sympy as S
from v2lib import N7, E12_in_n, nu, lam, X, c, Y

P = int(sys.argv[1]); DMAX = int(sys.argv[2])
n = [nu]
for j in range(1, 6):
    n.append(S.expand(X * n[-1] + lam * N7(j)))
E12 = S.expand(E12_in_n(n))
alpha = S.expand(E12.coeff(nu, 1).subs(lam, 0))
beta = S.expand(E12.coeff(lam, 1).subs(nu, 0))
assert S.expand(nu * alpha + lam * beta - E12) == 0
print('alpha =', S.factor(alpha))
print('beta  =', S.factor(beta))
print('gcd(alpha, beta) =', S.gcd(alpha, beta))
fn = S.lambdify((nu, lam, X, c, Y), n, 'math')
fa_ = S.lambdify((X, c, Y), alpha, 'math')
fb_ = S.lambdify((X, c, Y), beta, 'math')
rng = random.Random(1)


def point():
    x, cc, y = (rng.randrange(1, P) for _ in range(3))
    a = fa_(x, cc, y) % P
    bb = fb_(x, cc, y) % P
    return [int(v) % P for v in fn(bb, -a, x, cc, y)]


for d in range(1, DMAX + 1):
    mons = [e for e in itertools.product(range(d + 1), repeat=6) if sum(e) == d]
    npts = len(mons) + 40
    rows = []
    for _ in range(npts):
        p = point()
        pw = [[pow(p[i], e, P) for e in range(d + 1)] for i in range(6)]
        row = []
        for e in mons:
            v = 1
            for i in range(6):
                v = v * pw[i][e[i]] % P
            row.append(v)
        rows.append(row)
    A = flint.nmod_mat(rows, P)
    r = A.rank()
    print('degree %d: monomials %d, rank %d, vanishing forms %d' % (d, len(mons), r, len(mons) - r), flush=True)
