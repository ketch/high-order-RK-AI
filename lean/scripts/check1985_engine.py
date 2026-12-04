"""Independent checking engine for the blueprint lean/notes/butcher1985_blueprint.md.

Written without reusing butcher1985_engine.py.  Conventions:
* An operator is a dict {word: coeff}; a word is a string over 'A','C', leftmost letter acts last
  (as `act` in RKBound/Defs.lean).  'I' never appears: the empty string is the identity.
* mom(w) = (n+8)! * lam(w) * catMom n (|w|+1), with lam, catMom transcribed from Defs.lean:
      lam []      = 1,  lam (A::w) = lam w / (|w|+2),  lam (C::w) = lam w,
      catMom n k  = k! / (n+k+1)!.
  So every moment identity below is the Lean right side multiplied by (n+8)!.  Words longer than 6
  (outside Cat n 8 10) raise an exception.
* Index layer: explicit 10-stage tableau with free symbols a_ij (j<i), c_2..c_10 free (c_1 = 0),
  left vectors b or B (symbols), right vectors D (symbols).
"""
import sympy as sp

n = sp.Symbol('n')
MAXLEN = 6


def lam(w):
    if w == '':
        return sp.Integer(1)
    if w[0] == 'A':
        return lam(w[1:]) / (len(w[1:]) + 2)
    return lam(w[1:])


def fac_ratio(j):
    """(n+8)!/(n+j)! for j <= 8, as a polynomial in n."""
    assert j <= 8
    return sp.prod([n + k for k in range(j + 1, 9)])


def mom(w):
    if len(w) > MAXLEN:
        raise ValueError('word outside Cat n 8 10: ' + w)
    k = len(w) + 1
    # catMom n k * (n+8)! = k! * (n+8)!/(n+k+1)!
    return lam(w) * sp.factorial(k) * fac_ratio(k + 1)


def butcher_rhs(w):
    """(n+8)! times Butcher's (1.3) right side, read directly from p. 522:
    w = Z_{m-1}...Z_2, z_i = i for C, 1 for A, rhs = prod z_i/(n+m)!."""
    m = len(w) + 2
    z = 1
    for pos, L in enumerate(reversed(w)):
        if L == 'C':
            z *= pos + 2
    return sp.Integer(z) * fac_ratio(m)


# ---- operators
def op(*terms):
    d = {}
    for coeff, w in terms:
        d[w] = d.get(w, 0) + coeff
    return {k: v for k, v in d.items() if v != 0}


def add(*ops):
    d = {}
    for o in ops:
        for k, v in o.items():
            d[k] = d.get(k, 0) + v
    return {k: sp.expand(v) for k, v in d.items() if sp.expand(v) != 0}


def scal(x, o):
    return {k: x * v for k, v in o.items()}


def mul(*ops):
    res = {'': sp.Integer(1)}
    for o in ops:
        d = {}
        for k1, v1 in res.items():
            for k2, v2 in o.items():
                d[k1 + k2] = d.get(k1 + k2, 0) + v1 * v2
        res = d
    return {k: sp.expand(v) for k, v in res.items() if sp.expand(v) != 0}


A = {'A': sp.Integer(1)}
Cm = {'C': sp.Integer(1)}
ONE = {'': sp.Integer(1)}


def Cs(x):
    """C - x I"""
    return add(Cm, {'': -x})


def sC(x):
    """x I - C"""
    return add({'': x}, scal(-1, Cm))


def Apow(k):
    return mul(*([A] * k)) if k else ONE


def evaluate(o):
    """(n+8)! * b^T o c under Cat n 8 10."""
    return sp.expand(sum(v * mom(w) for w, v in o.items()))


def maxlen(o):
    return max(len(w) for w in o)


# ---- index layer
S10 = range(1, 11)
a = {(i, j): sp.Symbol(f'a{i}{j}' if i < 10 else f'a10_{j}') for i in S10 for j in S10 if j < i}
c = {i: (sp.Integer(0) if i == 1 else sp.Symbol(f'c{i}')) for i in S10}
b = {i: sp.Symbol(f'b{i}') for i in S10}


def applyA(v):
    return {i: sp.expand(sum(a[i, j] * v[j] for j in S10 if j < i)) for i in S10}


def applyC(v):
    return {i: sp.expand(c[i] * v[i]) for i in S10}


def apply_op(o, v):
    tot = {i: sp.Integer(0) for i in S10}
    for w, coeff in o.items():
        x = v
        for L in reversed(w):
            x = applyA(x) if L == 'A' else applyC(x)
        for i in S10:
            tot[i] += coeff * x[i]
    return {i: sp.expand(tot[i]) for i in S10}


def leftvec(o, base=None):
    """row vector base^T o  (base defaults to b)."""
    base = base or b
    # (base^T o)_k = sum_i base_i (o)_{ik}; compute by applying o to unit vectors
    res = {}
    for k in S10:
        e = {i: sp.Integer(1 if i == k else 0) for i in S10}
        col = apply_op(o, e)
        res[k] = sp.expand(sum(base[i] * col[i] for i in S10))
    return res


def dotv(u, v):
    return sp.expand(sum(u[i] * v[i] for i in S10))
