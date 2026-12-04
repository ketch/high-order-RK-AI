"""Shared helpers for the Butcher (1975) blueprint checks (lean/notes/butcher1975_blueprint.md).

Conventions (as in lean/RKBound/Defs.lean):
- a word is a tuple of letters 'A', 'C'; the word (Z1,...,Zl) acts on a vector v as Z1(Z2(...Zl v)).
- generalized scheme (Butcher (3.1)): free vectors c, d, strictly lower a, weights b.
- (m,n)-condition for the word w (tree t_w in T', r(t_w) = |w|+2):
      b^T (w d) = lamG(m, w) * catMom(n, |w|+m),
  lamG(m, []) = 1/m!, lamG(m, A::w) = lamG(m,w)/(|w|+m+1), lamG(m, C::w) = lamG(m,w),
  catMom(n,k) = k!/(n+k+1)!.
"""
from fractions import Fraction as Fr
from math import factorial
import itertools


def catMom(n, k):
    return Fr(factorial(k), factorial(n + k + 1))


def lamG(m, w):
    # w = (Z1,...,Zl), Z1 outermost
    if len(w) == 0:
        return Fr(1, factorial(m))
    head, tail = w[0], w[1:]
    if head == 'A':
        return lamG(m, tail) / (len(tail) + m + 1)
    return lamG(m, tail)


def cond_value(m, n, w):
    """Right side of the (m,n)-condition for the word w."""
    return lamG(m, w) * catMom(n, len(w) + m)


def words(maxlen):
    for L in range(maxlen + 1):
        for w in itertools.product('AC', repeat=L):
            yield w


def pair_value(m, n, row, col, p):
    """row: dict {left word X: coeff} meaning b^T X; col: dict {right word Y: coeff} meaning Y d.
    Returns (value of b^T X Y d summed, max word length). Raises if a word exceeds order p."""
    val = Fr(0)
    maxlen = -1
    for X, cx in row.items():
        for Y, cy in col.items():
            w = tuple(X) + tuple(Y)
            maxlen = max(maxlen, len(w))
            if len(w) + 2 > p:
                raise ValueError("word %s exceeds order %d" % (''.join(w), p))
            val += cx * cy * cond_value(m, n, w)
    return val, maxlen
