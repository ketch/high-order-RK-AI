"""gen.py: random spaces for the survey (own families).
 'node'  : W = {w in V_k: (J^j w)(xi) = 0 for q random pairs (xi, j)}, optional t^1..t^r coefficients zero
 'nodex' : as 'node' plus one random sparse rational functional (coefficient condition with small support)
 'sparse': W spanned by x random polynomials with few nonzero coefficients (as the h1_next sparse example)"""
import random
from fractions import Fraction as Fr
import spaces
XI = [1, 2, 3, -1, -2, Fr(1, 2), Fr(3, 2), Fr(-1, 2), 5, 7, Fr(2, 3), 4, -3]

def node(rng, q=2):
    k = rng.randint(q + 1, 10); r = rng.choice([0, 0, 0, 1, 2])
    if k - q - r < 1: r = 0
    conds = set()
    while len(conds) < q:
        conds.add((rng.choice(XI), rng.choice([0, 1, 2, 2, 3, 4])))
    conds = sorted(conds)
    return dict(k=k, r=r, conds=conds), spaces.node_space(k, conds, r)

def nodex(rng, q=1):
    k = rng.randint(q + 2, 10)
    conds = set()
    while len(conds) < q:
        conds.add((rng.choice(XI), rng.choice([0, 1, 2, 3])))
    conds = sorted(conds)
    supp = rng.sample(range(k), rng.randint(2, 3))
    e = [0] * k
    for s in supp: e[s] = rng.randint(-5, 5) or 1
    return dict(k=k, conds=conds, extra=e), spaces.node_space(k, conds, 0, extra=[e])

def sparse(rng):
    x = rng.randint(2, 4); d = rng.randint(x + 2, 9)
    W = []
    for i in range(x):
        p = [Fr(0)] * (d + 1)
        for s in rng.sample(range(1, d + 1), rng.randint(2, 3)): p[s] = Fr(rng.randint(-6, 6) or 1)
        W.append(p)
    return dict(d=d), W

def chain(rng, nn=2):
    """chains (J^j w)(xi) = 0, j0 <= j <= j0 + L, at nn random nodes (same L at each); optional coefficient rows"""
    L = rng.choice([0, 0, 1, 1, 2]); j0 = rng.choice([1, 2, 2, 3]); r = rng.choice([0, 0, 1])
    xis = rng.sample(XI, nn)
    conds = [(xi, j) for xi in xis for j in range(j0, j0 + L + 1)]
    k = len(conds) + r + rng.randint(1, 7)
    return dict(k=k, r=r, conds=conds), spaces.node_space(k, conds, r)

def gap(rng):
    """{w in V_k: (J^j w)(xi) = 0, (J^(j+2) w)(xi) = 0} (check B's Lemma I family for j = 0), k = 5..11"""
    k = rng.randint(5, 11); xi = rng.choice(XI); j = rng.choice([0, 0, 1])
    conds = [(xi, j), (xi, j + 2)]
    return dict(k=k, conds=conds), spaces.node_space(k, conds, 0)

def sharp(rng):
    """two-node chains sized so that x = 4 when W1 is as in the sharp examples"""
    L = rng.choice([0, 0, 1]); j0 = rng.choice([1, 2, 2, 3]); xis = rng.sample(XI, 2)
    conds = [(xi, j) for xi in xis for j in range(j0, j0 + L + 1)]
    k = len(conds) + 4
    return dict(k=k, conds=conds), spaces.node_space(k, conds, 0)

def node3(rng):
    return node(rng, 3)

def chain3(rng):
    return chain(rng, 3)

def pmix(rng):
    """kernel of q random integer combinations of point functionals E_j(xi): (J^j w)(xi) (j >= 0) or w^(-j)(xi) (j < 0)"""
    from fractions import Fraction as Fr
    import kx
    k = rng.randint(4, 10); q = rng.choice([2, 2, 3])
    rows = []
    for _ in range(q):
        row = [Fr(0)] * k
        for _ in range(rng.randint(1, 3)):
            j = rng.randint(-2, 3); xi = rng.randint(-3, 6)
            if xi == 0 and j >= 0: continue
            a = rng.choice([1, -1, 2, 3])
            row = [u + a * v for u, v in zip(row, spaces.Ifun(j, xi, k))]
        rows.append(row)
    N = kx.nullspace(rows, k)
    return dict(k=k, rows=[[str(v) for v in r] for r in rows]), [[Fr(0)] + v for v in N]

def chaind(rng):
    """1-2 chains of E_j(xi), j0 in -2..2 (derivative conditions allowed), L in 0..2"""
    nn = rng.choice([1, 2]); conds = []
    for xi in rng.sample([1, 2, 3, -1, -2, Fr(1, 2), 5], nn):
        j0 = rng.randint(-2, 2); L = rng.randint(0, 2)
        conds += [(xi, j) for j in range(j0, j0 + L + 1)]
    k = len(conds) + rng.randint(1, 6)
    return dict(k=k, conds=conds), spaces.node_space(k, conds, 0)

def gapsmall(rng):
    """{w in V_k: (J^j w)(xi) = 0, (J^(j+2) w)(xi) = 0}, k = 3..6 (includes check A's k = 4 example)"""
    k = rng.randint(3, 6); xi = rng.choice(XI); j = rng.choice([0, 0, 1, -1])
    conds = [(xi, j), (xi, j + 2)]
    return dict(k=k, conds=conds), spaces.node_space(k, conds, 0)
