"""families.py: my own generators of spaces W (coefficient rows of t^1..t^k), exact over Q.

 chain   : W = {w in V_k : E_j(xi) w = 0 for j in a chain j0..j0+L}, for 1-3 chains; E_j(xi) w = (J^j w)(xi) for j >= 0,
           w^(-j)(xi) for j < 0 (at xi = 0 only j < 0, i.e. coefficient functionals).  Optionally one random extra functional.
 pointmix: kernel of a few random integer combinations of E_j(xi), j = -2..3, xi in -3..6
 sparse  : span of random sparse integer polynomials
 gapfam  : check B's hand family {w : w(xi) = 0, (J^2 w)(xi) = 0}, optionally at two points
 mono    : spans of monomials (negative controls for the monomial condition)
Each generator returns a list of rows (lists of ints/Fractions), or None."""
from fractions import Fraction as Fr
from math import factorial
import random
from core import null_q

def E(j, xi, k):
    """the functional E_j(xi) on V_k as a row (values on t^1..t^k)"""
    row = []
    for a in range(1, k + 1):
        if j >= 0: row.append(Fr(factorial(a), factorial(a + j)) * Fr(xi) ** (a + j))
        else:
            i = -j
            row.append(Fr(factorial(a), factorial(a - i)) * Fr(xi) ** (a - i) if a >= i else Fr(0))
    return row

def kernel(rows, k):
    if not rows: return [[Fr(int(i == a)) for i in range(k)] for a in range(k)]
    return null_q(rows, k)

def chain(rng, k):
    nch = rng.choice([1, 2, 2, 3, 3])
    nodes = rng.sample([0, 1, 2, 3, 5, 7, -1, -2], nch)
    rows = []; desc = []
    for xi in nodes:
        if xi == 0: j0 = rng.choice([-3, -2, -1]); L = rng.randrange(0, -j0)
        else: j0 = rng.randrange(-2, 4); L = rng.randrange(0, 4)
        rows += [E(j, xi, k) for j in range(j0, j0 + L + 1)]; desc.append((xi, j0, L))
    if rng.random() < 0.3:
        xi = rng.choice([1, 2, 3, -1, 4]); r = [sum(rng.randrange(-3, 4) * e for e in col) for col in zip(*[E(j, xi, k) for j in range(-1, 3)])]
        rows.append(r); desc.append(('mix', xi))
    return kernel(rows, k), desc

def pointmix(rng, k):
    nf = rng.randrange(2, 5); rows = []
    for _ in range(nf):
        terms = [(rng.randrange(-2, 4), rng.randrange(-3, 7)) for _ in range(rng.randrange(1, 3))]
        r = [Fr(0)] * k
        for j, xi in terms:
            if xi == 0 and j >= 0: continue
            cf = rng.choice([-3, -2, -1, 1, 2, 3])
            r = [a + cf * e for a, e in zip(r, E(j, xi, k))]
        rows.append(r)
    return kernel(rows, k), ('pointmix', nf)

def sparse(rng, k):
    x = rng.randrange(2, k)
    rows = []
    for _ in range(x):
        r = [0] * k
        for a in rng.sample(range(k), rng.randrange(1, 4)): r[a] = rng.choice([-3, -2, -1, 1, 2, 3])
        rows.append(r)
    return rows, ('sparse', x)

def gapfam(rng, k):
    xis = rng.sample([1, 2, 3, -1, 5], rng.choice([1, 2]))
    rows = []
    for xi in xis: rows += [E(-0, xi, k) if False else E(0, xi, k), E(2, xi, k)]
    # E(0, xi) is the value w(xi)
    return kernel(rows, k), ('gap', tuple(xis))

def mono(rng, k):
    ex = sorted(rng.sample(range(1, k + 1), rng.randrange(2, min(k, 6) + 1)))
    return [[1 if a == e else 0 for a in range(1, k + 1)] for e in ex], ('mono', tuple(ex))

GENS = dict(chain=chain, pointmix=pointmix, sparse=sparse, gapfam=gapfam, mono=mono)
