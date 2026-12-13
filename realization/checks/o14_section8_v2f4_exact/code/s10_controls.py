"""Step 10: planted controls for the elimination of X, Y, lam (exact, over Q).

1. Planted genuine moment vectors: random rational X, c, Y, lam; n_1 chosen so that E12 = 0 (E12 is linear
   in n_1 with coefficient alpha below; if alpha = 0 the point is redrawn); n_{j+1} = X n_j + lam N7(j).
   All five stage-nine equations and E12 hold by construction; check rho_1 = rho_2 = rho_3 = 0 exactly,
   including points with lam = 0 (every fifth trial).
2. Perturbed vectors (n_6 + 1): at least one rho_i must be nonzero (the test is not vacuous).
Usage: python3 s10_controls.py"""
import random
import sympy as S
from v2lib import N7, E12_in_n

rng = random.Random(20261213)
n1 = S.Symbol('n1')


def rhos(n, c):
    D = 6 * n[4] - 15 * c * n[3] + 10 * c**2 * n[2]
    A = 6 * n[5] - 15 * c * n[4] + 10 * c**2 * n[3]
    Bp = 4 * n[5] - 9 * c * n[4] + 5 * c**2 * n[3]
    H = [None] + [n[j] * D - n[j - 1] * A for j in range(1, 6)]
    return [S.expand(D * H[i + 2] - (c * D + Bp) * H[i + 1] + c * Bp * H[i]) for i in (1, 2, 3)], D


def planted(X, c, Y, lam):
    n = [n1]
    for j in range(1, 6):
        n.append(S.expand(X * n[-1] + lam * N7(j, c, Y)))
    e = S.expand(E12_in_n(n, c, Y))
    al = e.coeff(n1, 1)
    if al == 0:
        return None
    v = S.solve(e, n1)[0]
    return [S.expand(x.subs(n1, v)) for x in n]


ok = bad = tested = det = 0
for trial in range(40):
    fr = lambda: S.Rational(rng.randint(-30, 30), rng.randint(1, 9))
    X, c, Y = fr(), fr(), fr()
    lam = 0 if trial % 5 == 0 else fr()
    if c == 0 or Y == 0 or Y == c:
        continue
    n = planted(X, c, Y, lam)
    if n is None or all(x == 0 for x in n):
        continue
    tested += 1
    r, D = rhos(n, c)
    if all(x == 0 for x in r):
        ok += 1
    else:
        bad += 1
    n2 = list(n); n2[5] += 1
    r2, _ = rhos(n2, c)
    if all(x == 0 for x in r2):
        print('perturbation not detected at trial', trial)
    else:
        det += 1
print('[X] planted genuine points: %d tested, rho_1 = rho_2 = rho_3 = 0 at %d, nonzero at %d' % (tested, ok, bad))
print('[X] perturbed points (n_6 + 1): some rho_i nonzero at %d of %d' % (det, tested))
assert bad == 0 and ok == tested
