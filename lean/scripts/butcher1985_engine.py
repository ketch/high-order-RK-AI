"""Moment engine for checking J. C. Butcher, "The non-existence of ten stage eighth order explicit
Runge-Kutta methods", BIT 25 (1985) 521-540.

Conventions (Butcher's 1-based stage numbering is used throughout the scripts):

* A word is a tuple of letters 'A', 'C'.  The word (Z_1, ..., Z_l) acts on a vector v as
  Z_1(Z_2(...(Z_l v))), as in lean/RKBound/Defs.lean (`act`).
* An operator is a non-commutative polynomial in A and C with commutative scalar coefficients:
  a dict {word: sympy expression}.  Products concatenate words.  A diagonal shift (C - x I) is
  {('C',): 1, (): -x}.
* An expression  b^T  L  M  R  c  (L, M, R operators) is evaluated by expanding L*M*R into words and
  replacing  b^T w c  by its value under Butcher's (1.3):
      b^T Z_{m-1} ... Z_2 c = z_2 ... z_{m-1} / (n+m)!,  m = |w| + 2 <= 8,
  which is the project's  lam(w) * catMom n (|w|+1)  (Defs.lean).  Words of length > 6 are NOT
  covered by (1.3); the evaluator records them and (by default) raises.
* 1/(n+j)! is represented as  F * prod_{k=j+1}^{8} (n+k)  with the symbol F = 1/(n+8)!.  For j > 8
  it is F / prod_{k=9}^{j}(n+k).  So all identities are identities in Q(n)[symbols] * F.
"""
import sympy as sp
from functools import reduce

n = sp.Symbol('n')
F = sp.Symbol('F')  # stands for 1/(n+8)!


def ifac(j):
    """1/(n+j)! expressed through F = 1/(n+8)!."""
    if j <= 8:
        return F * sp.prod([n + k for k in range(j + 1, 9)])
    return F / sp.prod([n + k for k in range(9, j + 1)])


def lam(w):
    """lam w of Defs.lean: w applied to the polynomial t gives lam(w) t^(|w|+1)."""
    if len(w) == 0:
        return sp.Integer(1)
    head, rest = w[0], w[1:]
    if head == 'A':
        return lam(rest) / (len(rest) + 2)
    return lam(rest)


def butcher_rhs(w):
    """Right side of (1.3) for b^T w c, read with Butcher's indexing: w = Z_{m-1} ... Z_2."""
    m = len(w) + 2
    # Z_i for i = 2..m-1; the word is listed from Z_{m-1} (leftmost) to Z_2 (rightmost)
    z = sp.Integer(1)
    for pos, letter in enumerate(reversed(w)):
        i = pos + 2
        if letter == 'C':
            z *= i
    return z * ifac(m)


def project_rhs(w):
    """lam w * catMom n (|w|+1),  catMom n k = k!/(n+k+1)!."""
    k = len(w) + 1
    return lam(w) * sp.factorial(k) * ifac(k + 1)


class Op:
    def __init__(self, d=None):
        self.d = {}
        if d:
            for k, v in d.items():
                v = sp.expand(v)
                if v != 0:
                    self.d[tuple(k)] = v

    @staticmethod
    def word(*letters, coeff=1):
        return Op({tuple(letters): coeff})

    @staticmethod
    def scalar(x):
        return Op({(): x})

    def __add__(self, other):
        if not isinstance(other, Op):
            other = Op.scalar(other)
        d = dict(self.d)
        for k, v in other.d.items():
            d[k] = d.get(k, 0) + v
        return Op(d)

    __radd__ = __add__

    def __neg__(self):
        return Op({k: -v for k, v in self.d.items()})

    def __sub__(self, other):
        if not isinstance(other, Op):
            other = Op.scalar(other)
        return self + (-other)

    def __rsub__(self, other):
        return Op.scalar(other) - self

    def __mul__(self, other):
        if not isinstance(other, Op):
            return Op({k: v * other for k, v in self.d.items()})
        d = {}
        for k1, v1 in self.d.items():
            for k2, v2 in other.d.items():
                k = k1 + k2
                d[k] = d.get(k, 0) + v1 * v2
        return Op(d)

    def __rmul__(self, other):
        return Op({k: other * v for k, v in self.d.items()})

    def maxlen(self):
        return max((len(k) for k in self.d), default=0)


I = Op.scalar(1)
A = Op.word('A')
C = Op.word('C')


def prod(*ops):
    return reduce(lambda x, y: x * y, ops, I)


class TooLong(Exception):
    pass


def evaluate(op, maxlen=6, strict=True):
    """Value of b^T op c under (1.3).  Returns (value, set of word lengths used)."""
    val = 0
    lengths = set()
    for w, coeff in op.d.items():
        lengths.add(len(w))
        if len(w) > maxlen:
            if strict:
                raise TooLong(w)
            continue
        val += coeff * butcher_rhs(w)
    return sp.expand(val), lengths


def is_zero(expr):
    return sp.simplify(sp.together(sp.expand(expr))) == 0


# ---------------------------------------------------------------- tableau scalars and case data
b8, b9, b10 = sp.symbols('b8 b9 b10')
c2, c3, c4, c5, c6, c7, c8, c9, c10 = sp.symbols('c2 c3 c4 c5 c6 c7 c8 c9 c10')
a32, a98, a109 = sp.symbols('a32 a98 a109')
th1, th2, ph1, ph2 = sp.symbols('theta1 theta2 phi1 phi2')

# left vectors B^T = b^T * OpB ; P, Q as in Butcher p. 522-523
BCASES = {
    'A': dict(op=b9 * (c10 - c9) * A * A - b10 * a109 * ((c10 * I - C) * A),
              P=b9 * (c10 - c9) - (n + 1) * b10 * a109, Q=b10 * a109 * (1 - c10)),
    'B': dict(op=A * (c8 * I - C), P=n + 2, Q=-(1 - c8)),
    'C': dict(op=b8 * (1 - c8) * (c9 - c8) * ((I - C) * A)
              - b9 * (1 - c9) * a98 * ((I - C) * (c9 * I - C)),
              P=(n + 1) * b8 * (1 - c8) * (c9 - c8) - (n + 1) * (n + 2) * b9 * (1 - c9) * a98,
              Q=(n + 1) * b9 * (1 - c9) ** 2 * a98),
    'D': dict(op=(I - C) * A, P=n + 1, Q=sp.Integer(0)),
    'E': dict(op=(n + 2) * ((I - C) * A) - (I - C) * (c9 * I - C), P=sp.Integer(0),
              Q=(n + 1) * (1 - c9)),
    'F': dict(op=(n + 1) * A * A - (c10 * I - C) * A, P=sp.Integer(0), Q=1 - c10),
}
# B-bar (p. 523): Bbar_i = b_i (1-c_i)(1-th1-c_i)(1-th2-c_i)/((n+1)(n+2)(n+3))
BBAR = dict(op=(I - C) * ((1 - th1) * I - C) * ((1 - th2) * I - C) * (1 / ((n + 1) * (n + 2) * (n + 3))),
            P=-(th1 + th2) / (n + 3), Q=th1 * th2 / ((n + 2) * (n + 3)))
# B-tilde (p. 523, case F): Btilde_j = ((n+1) sum_i b_i a_ij - b_j (c10 - c_j)) (c8 - c_j)
BTIL = dict(op=((n + 1) * A - (c10 * I - C)) * (c8 * I - C),
            P=(n + 1) * (1 - c10), Q=-(1 - c8) * (1 - c10))

# right vectors D = OpD c ; R, S as on p. 523
DCASES = {
    'a': dict(op=c3 * (c3 - c2) * A - a32 * c2 * (C - c2 * I),
              R=c3 * (c3 - c2) - 2 * a32 * c2, S=a32 * c2 ** 2),
    'b': dict(op=A, R=sp.Integer(1), S=sp.Integer(0)),
    'c': dict(op=2 * A - (C - c2 * I), R=sp.Integer(0), S=c2),
}
DBAR = dict(op=sp.Rational(1, 6) * ((C - ph1 * I) * (C - ph2 * I)),
            R=-(ph1 + ph2) / 3, S=ph1 * ph2 / 6)


def u(k, P, Q):
    """u_k = P/(8-k+n)! + Q/(7-k+n)!  (p. 524)."""
    return P * ifac(8 - k) + Q * ifac(7 - k)


def ubar(k, Pb, Qb):
    """ubar_k = 1/(8-k+n)! + Pbar/(7-k+n)! + Qbar/(6-k+n)!  (p. 525)."""
    return ifac(8 - k) + Pb * ifac(7 - k) + Qb * ifac(6 - k)


def util(k, Pt, Qt):
    """utilde_k = Ptilde/(7-k+n)! + Qtilde/(6-k+n)!  (p. 525)."""
    return Pt * ifac(7 - k) + Qt * ifac(6 - k)


def shift(x):
    """The diagonal operator C - x I."""
    return C - x * I


if __name__ == '__main__':
    # self-test: Butcher's (1.3) normalization equals the project's lam * catMom
    import itertools
    for L in range(0, 7):
        for w in itertools.product('AC', repeat=L):
            assert sp.simplify(butcher_rhs(w) - project_rhs(w)) == 0, w
    print('(1.3) rhs == lam(w)*catMom n (|w|+1) for all 127 words of length <= 6: OK')
    # check ifac against factorial ratios at a few numeric n
    for nn in range(0, 5):
        for j in range(0, 11):
            lhs = ifac(j).subs({n: nn, F: sp.Integer(1) / sp.factorial(nn + 8)})
            assert lhs == sp.Integer(1) / sp.factorial(nn + j), (nn, j)
    print('ifac self-test OK')
