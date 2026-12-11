"""spaces.py: own generators of spaces (check B of h1_next / h1_t1).
node_space(k, conds, r): W = {w in V_k : (J^j w)(xi) = 0 for (xi, j) in conds, coefficients of t^1..t^r zero}
(V_k = polynomials of degree <= k vanishing at 0).  load(file): the JSON format of the notes."""
import json
from fractions import Fraction as Fr
from math import factorial
import kx


def Ifun(j, xi, k):
    """values of w -> (J^j w)(xi) on t^1..t^k; for j < 0 the derivative w^(-j)(xi) (at xi = 0 a coefficient)"""
    xi = Fr(xi)
    return [Fr(factorial(n), factorial(n + j)) * xi ** (n + j) if n + j >= 0 else Fr(0) for n in range(1, k + 1)]


def node_space(k, conds, r=0, extra=()):
    rows = [Ifun(j, xi, k) for xi, j in conds]
    rows += [[Fr(int(n == l)) for n in range(1, k + 1)] for l in range(1, r + 1)]
    rows += [list(map(Fr, e)) for e in extra]
    N = kx.nullspace(rows, k)
    return [[Fr(0)] + v for v in N]


def load(fn):
    return kx.from_rows(json.load(open(fn)))
