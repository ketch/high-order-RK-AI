"""Exact arithmetic for spancheck.py: the ring Q[x]/(g) (with Q = Q[x]/(x) as the case of degree 1) and the prime
field F_P, plus polynomial helpers over Q and over F_P.

Pure Python (integers and fractions.Fraction); no third-party packages. See README.md for why.

Conventions: a polynomial is a list of coefficients, constant term first. g is always made monic.

NumberRing elements are pairs (nums, den): nums a list of d Python ints, den a positive int, meaning
(sum_k nums[k] x^k) / den, reduced modulo g, with gcd(den, nums...) = 1. The representation is unique, so an element
is zero exactly when all nums are zero. Products are reduced with the precomputed residues x^k mod g
(k = d..2d-2), written with one common denominator D.

inv_or_split(a) returns the inverse of a unit, or raises Split(h) with a proper monic factor h = gcd(a, g) of g; this is
how the program works in Q[x]/(g) when g is reducible ("dynamic evaluation"): see NOTES.md, Section 3.
"""
import sys
from fractions import Fraction
from math import gcd

# no limit on int <-> str conversion (Python >= 3.11 limits it to 4300 digits by default; residuals can be longer)
if hasattr(sys, 'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)


class Split(Exception):
    """a non-unit, nonzero element was met in Q[x]/(g); h = gcd(element, g) is a proper monic factor of g"""

    def __init__(self, h):
        super().__init__('zero divisor: g has the proper factor of degree %d' % (len(h) - 1))
        self.h = h


# ---------------------------------------------------------------------------------------------------- Q[x] helpers

def pnorm(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a


def pdeg(a):
    return len(pnorm(a)) - 1  # -1 for the zero polynomial


def padd(a, b):
    n = max(len(a), len(b))
    return pnorm([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)])


def psub(a, b):
    n = max(len(a), len(b))
    return pnorm([(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)])


def pmul(a, b):
    if not a or not b:
        return []
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return pnorm(r)


def pscale(a, c):
    return pnorm([c * x for x in a])


def pdivmod(a, b):
    """division with remainder over Q (b nonzero)"""
    a = [Fraction(x) for x in pnorm(a)]
    b = [Fraction(x) for x in pnorm(b)]
    if not b:
        raise ZeroDivisionError('polynomial division by zero')
    db, lb = len(b) - 1, b[-1]
    q = [Fraction(0)] * max(len(a) - db, 1)
    while len(a) - 1 >= db and a:
        k = len(a) - 1 - db
        c = a[-1] / lb
        q[k] = c
        for i in range(db + 1):
            a[k + i] -= c * b[i]
        a = pnorm(a)
    return pnorm(q), a


def pmonic(a):
    a = pnorm(a)
    if not a:
        raise ZeroDivisionError('zero polynomial has no monic form')
    lc = Fraction(a[-1])
    return [Fraction(x) / lc for x in a]


def pxgcd(a, b):
    """(h, s, t) with s a + t b = h = monic gcd(a, b), over Q; a, b not both zero"""
    r0, r1 = [Fraction(x) for x in pnorm(a)], [Fraction(x) for x in pnorm(b)]
    s0, s1, t0, t1 = [Fraction(1)], [], [], [Fraction(1)]
    while r1:
        q, r = pdivmod(r0, r1)
        r0, r1 = r1, r
        s0, s1 = s1, psub(s0, pmul(q, s1))
        t0, t1 = t1, psub(t0, pmul(q, t1))
    lc = r0[-1]
    return [x / lc for x in r0], [x / lc for x in s0], [x / lc for x in t0]


def pgcd(a, b):
    return pxgcd(a, b)[0]


def pderiv(a):
    return pnorm([k * a[k] for k in range(1, len(a))])


def peval(a, x):
    r = 0
    for c in reversed(a):
        r = r * x + c
    return r


def squarefree_part(a):
    """a / gcd(a, a'), monic"""
    a = pmonic(a)
    h = pgcd(a, pderiv(a)) if len(a) > 2 else [Fraction(1)]
    q, r = pdivmod(a, h)
    if r:
        raise RuntimeError('internal error: gcd(a, a\') does not divide a')
    return pmonic(q)


def sturm_count(a, lo, hi):
    """number of distinct real roots of a in the half-open interval (lo, hi], by Sturm's theorem (exact)"""
    a = pmonic(a)
    seq = [a, pderiv(a)]
    while seq[-1] and pdeg(seq[-1]) > 0:
        _, r = pdivmod(seq[-2], seq[-1])
        seq.append(pscale(r, -1))
    seq = [s for s in seq if s]

    def changes(x):
        signs = [peval(s, x) for s in seq]
        signs = [v for v in signs if v != 0]
        return sum(1 for u, v in zip(signs, signs[1:]) if (u > 0) != (v > 0))
    return changes(Fraction(lo)) - changes(Fraction(hi))


def value_at_root(r, g, lo, hi, rel=Fraction(1, 10 ** 6), max_bisections=200000):
    """Approximate value of the polynomial r at the root theta of g in (lo, hi), where g (rational coefficients) has
    exactly one root in (lo, hi), a simple one, and g(lo), g(hi) are nonzero with opposite signs. Bisects the
    interval exactly (rationals) until |r(mid) - r(theta)| <= rel |r(mid)| is guaranteed by the bound
    |r(mid) - r(theta)| <= (width/2) max_{[lo, hi]} |r'| <= (width/2) sum_k k |r_k| M^(k-1), M = max(|lo|, |hi|).
    Returns the rational r(mid), or None if r(theta) seems to be 0 (no such bound after max_bisections)."""
    lo, hi = Fraction(lo), Fraction(hi)
    slo = peval(g, lo) > 0
    if peval(g, lo) == 0 or peval(g, hi) == 0 or (peval(g, hi) > 0) == slo:
        raise ValueError('value_at_root: g has no sign change on the interval')
    M = max(abs(lo), abs(hi))
    dr = [abs(Fraction(c)) for c in pderiv(r)]
    B = peval(dr, M) if dr else Fraction(0)
    n = 0
    while True:
        mid = (lo + hi) / 2
        val = peval(r, mid)
        if (hi - lo) / 2 * B <= rel * abs(val):
            return val
        if n >= max_bisections:
            return None
        for _ in range(16):
            mid = (lo + hi) / 2
            v = peval(g, mid)
            if v == 0:
                return peval(r, mid)  # mid is the root itself
            if (v > 0) == slo:
                lo = mid
            else:
                hi = mid
            n += 1


def fmt_sci(v, digits=4):
    """a rational (or int) in scientific notation with the given number of significant digits; no overflow or
    underflow for huge or tiny values"""
    v = Fraction(v)
    if v == 0:
        return '0'
    sign = '-' if v < 0 else ''
    v = abs(v)
    e = len(str(v.numerator)) - len(str(v.denominator))
    mant = v / Fraction(10) ** e
    while mant >= 10:
        mant /= 10
        e += 1
    while mant < 1:
        mant *= 10
        e -= 1
    ms, es = ('%.*e' % (digits - 1, float(mant))).split('e')
    return '%s%se%+03d' % (sign, ms, e + int(es))


# ---------------------------------------------------------------------------------------------------- the ring Q[x]/(g)

class NumberRing:
    """Q[x]/(g) for a monic g with rational coefficients (degree d >= 1). For g = x this is Q."""

    def __init__(self, g):
        g = pmonic(g)
        self.g = g  # monic, Fractions
        d = self.d = len(g) - 1
        if d < 1:
            raise ValueError('modulus of degree 0')
        # residues of x^k mod g for k = d .. 2d-2, as Fractions, then with a common denominator D
        res = []
        cur = [-c for c in g[:d]]  # x^d
        for k in range(d, 2 * d - 1):
            res.append(cur)
            top = cur[-1]  # x * cur, reduced
            cur = [Fraction(0)] + cur[:-1]
            cur = [c - top * gc for c, gc in zip(cur, g[:d])]
        D = 1
        for r in res:
            for c in r:
                D = D * c.denominator // gcd(D, c.denominator)
        self.D = D
        self.Rn = [[int(c * D) for c in r] for r in res]
        self.zero = ([0] * d, 1)
        self.one = ([1] + [0] * (d - 1), 1)

    def _norm(self, nums, den):
        q = gcd(den, *nums)
        if q != 1:
            nums = [x // q for x in nums]
            den //= q
        if not any(nums):
            return ([0] * self.d, 1)
        return (nums, den)

    def from_poly(self, coeffs):
        """element of Q[x]/(g) given by a polynomial with rational coefficients (any degree)"""
        c = [Fraction(x) for x in coeffs]
        if len(c) > self.d:
            _, c = pdivmod(c, self.g)
        c = list(c) + [Fraction(0)] * (self.d - len(c))
        den = 1
        for x in c:
            den = den * x.denominator // gcd(den, x.denominator)
        return self._norm([int(x * den) for x in c], den)

    def from_rational(self, q):
        return self.from_poly([Fraction(q)])

    def to_poly(self, a):
        nums, den = a
        return pnorm([Fraction(x, den) for x in nums])

    def is_zero(self, a):
        return not any(a[0])

    def add(self, a, b):
        an, ad = a
        bn, bd = b
        if ad == bd:
            return self._norm([x + y for x, y in zip(an, bn)], ad)
        return self._norm([x * bd + y * ad for x, y in zip(an, bn)], ad * bd)

    def sub(self, a, b):
        an, ad = a
        bn, bd = b
        if ad == bd:
            return self._norm([x - y for x, y in zip(an, bn)], ad)
        return self._norm([x * bd - y * ad for x, y in zip(an, bn)], ad * bd)

    def mul(self, a, b):
        an, ad = a
        bn, bd = b
        d = self.d
        if d == 1:
            return self._norm([an[0] * bn[0]], ad * bd)
        prod = [0] * (2 * d - 1)
        for i, x in enumerate(an):
            if x:
                for j, y in enumerate(bn):
                    if y:
                        prod[i + j] += x * y
        D = self.D
        low = prod[:d] if D == 1 else [x * D for x in prod[:d]]
        for k in range(d, 2 * d - 1):
            c = prod[k]
            if c:
                for i, r in enumerate(self.Rn[k - d]):
                    if r:
                        low[i] += c * r
        return self._norm(low, ad * bd * D)

    def _mul_raw(self, a, b):
        """product as (nums, den) without the final gcd normalization"""
        an, ad = a
        bn, bd = b
        d = self.d
        if d == 1:
            return [an[0] * bn[0]], ad * bd
        prod = [0] * (2 * d - 1)
        for i, x in enumerate(an):
            if x:
                for j, y in enumerate(bn):
                    if y:
                        prod[i + j] += x * y
        D = self.D
        low = prod[:d] if D == 1 else [x * D for x in prod[:d]]
        for k in range(d, 2 * d - 1):
            c = prod[k]
            if c:
                for i, r in enumerate(self.Rn[k - d]):
                    if r:
                        low[i] += c * r
        return low, ad * bd * D

    def dot(self, pairs):
        """sum of x*y over the pairs, with one normalization at the end (common denominator)"""
        raws = [self._mul_raw(x, y) for x, y in pairs]
        if not raws:
            return self.zero
        L = 1
        for _, den in raws:
            L = L * den // gcd(L, den)
        acc = [0] * self.d
        for nums, den in raws:
            f = L // den
            for i, x in enumerate(nums):
                if x:
                    acc[i] += x * f
        return self._norm(acc, L)

    def inv_or_split(self, a):
        """inverse of a; raises Split if a is a nonzero non-unit; ZeroDivisionError if a = 0"""
        if self.is_zero(a):
            raise ZeroDivisionError('inverse of zero')
        if self.d == 1:
            nums, den = a
            return self._norm([den if nums[0] > 0 else -den], abs(nums[0]))
        h, s, _ = pxgcd(self.to_poly(a), self.g)
        if len(h) > 1:
            raise Split(h)
        return self.from_poly(s)

    def tostr(self, a, digits=60):
        nums, den = a
        if self.d == 1:
            v = Fraction(nums[0], den)
            t = str(v)
            return t if len(t) <= digits else '%s... (%d digits / %d digits)' % (t[:20], len(str(abs(v.numerator))),
                                                                              len(str(v.denominator)))
        nz = sum(1 for x in nums if x)
        h = max(len(str(abs(x))) for x in nums)
        return '<element of Q[x]/(g): %d nonzero coefficients, numerators up to %d digits, denominator %d digits>' % (
            nz, h, len(str(den)))


# ---------------------------------------------------------------------------------------------------- the field F_P

def is_probable_prime(n):
    """Miller-Rabin with the first 20 prime bases: deterministic for n < 3.3e24, probabilistic above"""
    if n < 2:
        return False
    small = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71]
    for q in small:
        if n % q == 0:
            return n == q
    d, r = n - 1, 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in small:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


class PrimeField:
    def __init__(self, P):
        if not is_probable_prime(P):
            raise ValueError('%d is not prime' % P)
        self.P = P
        self.zero, self.one = 0, 1
        self.d = 1

    def from_rational(self, q):
        q = Fraction(q)
        if q.denominator % self.P == 0:
            raise ZeroDivisionError('denominator of %s is divisible by P = %d' % (q, self.P))
        return q.numerator * pow(q.denominator, -1, self.P) % self.P

    def is_zero(self, a):
        return a == 0

    def add(self, a, b):
        return (a + b) % self.P

    def sub(self, a, b):
        return (a - b) % self.P

    def mul(self, a, b):
        return a * b % self.P

    def dot(self, pairs):
        return sum(x * y for x, y in pairs) % self.P

    def inv_or_split(self, a):
        if a == 0:
            raise ZeroDivisionError('inverse of zero')
        return pow(a, -1, self.P)

    def tostr(self, a, digits=60):
        return str(a)


# ---------------------------------------------------------------------------------------------------- roots mod P

def _fp_trim(a):
    while a and a[-1] == 0:
        a.pop()
    return a


def _fp_mulmod(a, b, m, P):
    """a*b mod (m, P); m monic"""
    if not a or not b:
        return []
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] = (r[i + j] + x * y) % P
    return _fp_rem(r, m, P)


def _fp_rem(a, m, P):
    a = _fp_trim([x % P for x in a])
    dm = len(m) - 1
    inv = pow(m[-1], -1, P)
    while len(a) - 1 >= dm:
        c = a[-1] * inv % P
        k = len(a) - 1 - dm
        for i in range(dm + 1):
            a[k + i] = (a[k + i] - c * m[i]) % P
        a = _fp_trim(a)
    return a


def _fp_gcd(a, b, P):
    a, b = _fp_trim([x % P for x in a]), _fp_trim([x % P for x in b])
    while b:
        a, b = b, _fp_rem(a, b, P)
    if a:
        inv = pow(a[-1], -1, P)
        a = [x * inv % P for x in a]
    return a


def _fp_powmod(base, e, m, P):
    result, b = [1], _fp_rem(base, m, P)
    while e:
        if e & 1:
            result = _fp_mulmod(result, b, m, P)
        b = _fp_mulmod(b, b, m, P)
        e >>= 1
    return result


def roots_mod_p(poly, P, seed=1):
    """all roots in F_P of a polynomial with P-integral rational coefficients whose leading coefficient is a P-unit"""
    import random
    rnd = random.Random(seed)
    F = PrimeField(P)
    m = [F.from_rational(c) for c in pnorm(poly)]
    if not m or m[-1] == 0:
        raise ValueError('leading coefficient divisible by P')
    inv = pow(m[-1], -1, P)
    m = [x * inv % P for x in m]
    if len(m) == 1:
        return []
    # product of the distinct linear factors: gcd(m, x^P - x)
    xp = _fp_powmod([0, 1], P, m, P)
    lin = _fp_gcd(m, _fp_trim([(c - (1 if i == 1 else 0)) % P for i, c in enumerate(xp + [0] * max(0, 2 - len(xp)))]), P)
    roots = []

    def split(f):
        if len(f) <= 1:
            return
        if len(f) == 2:
            roots.append((-f[0]) * pow(f[1], -1, P) % P)
            return
        if P == 2:
            for r in (0, 1):
                if peval(f, r) % 2 == 0:
                    roots.append(r)
            return
        while True:
            a = rnd.randrange(P)
            h = _fp_powmod([a, 1], (P - 1) // 2, f, P)
            h = _fp_trim([(c - (1 if i == 0 else 0)) % P for i, c in enumerate(h + [0] * max(0, 1 - len(h)))])
            q = _fp_gcd(f, h, P)
            if 1 < len(q) < len(f):
                split(q)
                # f / q
                rest, r = _fp_divexact(f, q, P)
                split(rest)
                return

    split(lin)
    return sorted(roots)


def _fp_divexact(a, b, P):
    a = list(a)
    db = len(b) - 1
    inv = pow(b[-1], -1, P)
    q = [0] * (len(a) - db)
    while len(a) - 1 >= db and a:
        c = a[-1] * inv % P
        k = len(a) - 1 - db
        q[k] = c
        for i in range(db + 1):
            a[k + i] = (a[k + i] - c * b[i]) % P
        a = _fp_trim(a)
    if a:
        raise RuntimeError('internal error: inexact division modulo P')
    return q, a


# ---------------------------------------------------------------------------------------------------- tower algebras

class NotUnit(Exception):
    """a nonzero non-unit (zero divisor) in a tower algebra: the algebra is not a field; this program does not split
    towers (convert to one variable, or give the component)"""


def _fvec_mul(a, b, tab, D):
    """product in an algebra with dense Fraction structure constants tab[i][j] = list of (k, Fraction)"""
    r = [Fraction(0)] * D
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    xy = x * y
                    for k, c in tab[i][j]:
                        r[k] += xy * c
    return r


def build_tower(rels, nvars):
    """rels: list of (name, {exponent tuple (length nvars): Fraction}) with relation i monic in variable i and using
    variables 0..i only. Returns (D, tab, gens): dimension, structure constants (tab[i][j] = list of (k, Fraction)),
    and the coordinate vectors of the variables. Basis: monomials y1^e1 ... yn^en, e_i < d_i, index
    e1 + d1 e2 + d1 d2 e3 + ...; index 0 is 1."""
    D, tab, gens = 1, [[[(0, Fraction(1))]]], []
    for lvl, (name, rel) in enumerate(rels):
        dn = max(e[lvl] for e in rel)
        # coefficients of the relation as polynomials in the earlier variables -> vectors of the current algebra
        coeffs = [[Fraction(0)] * D for _ in range(dn + 1)]
        for e, c in rel.items():
            if any(e[lvl + 1:]):
                raise ValueError('relation for %s uses a later variable' % name)
            v = _monomial(e[:lvl], gens, tab, D)
            k = e[lvl]
            coeffs[k] = [x + c * y for x, y in zip(coeffs[k], v)]
        one = [Fraction(1)] + [Fraction(0)] * (D - 1)
        if coeffs[dn] != one:
            raise ValueError('relation for %s is not monic' % name)
        m = coeffs[:dn]
        Dn = D * dn
        newtab = [[None] * Dn for _ in range(Dn)]
        for i in range(D):
            for j in range(D):
                w = [Fraction(0)] * D
                for kk, c in tab[i][j]:
                    w[kk] += c
                for k in range(dn):
                    for l in range(dn):
                        poly = [[Fraction(0)] * D for _ in range(2 * dn - 1)]
                        poly[k + l] = list(w)
                        for t in range(2 * dn - 2, dn - 1, -1):
                            c = poly[t]
                            if any(c):
                                poly[t] = [Fraction(0)] * D
                                for r in range(dn):
                                    if any(m[r]):
                                        cm = _fvec_mul(c, m[r], tab, D)
                                        poly[t - dn + r] = [x - y for x, y in zip(poly[t - dn + r], cm)]
                        flat = [x for t in range(dn) for x in poly[t]]
                        newtab[i + D * k][j + D * l] = [(q, x) for q, x in enumerate(flat) if x]
        # variables in the new basis
        gens = [list(g) + [Fraction(0)] * (Dn - D) for g in gens]  # e_i (degree 0 in the new variable)
        y = [Fraction(0)] * Dn
        if dn >= 2:
            y[D] = Fraction(1)
        else:  # degree 1: y = -m0
            y[:D] = [-x for x in m[0]]
        gens.append(y)
        D, tab = Dn, newtab
    return D, tab, gens


def _monomial(e, gens, tab, D):
    v = [Fraction(1)] + [Fraction(0)] * (D - 1)
    for g, k in zip(gens, e):
        for _ in range(k):
            v = _fvec_mul(v, g, tab, D)
    return v


class AlgebraRing:
    """a commutative Q-algebra with basis e_0 = 1, e_1, ..., e_(D-1) and structure constants; elements (nums, den)
    as in NumberRing. Built from a tower by build_tower. Inverses by solving the D x D system of multiplication by
    the element; a nonzero non-unit raises NotUnit."""

    def __init__(self, D, tab):
        self.D = self.d = D
        den = 1
        for row in tab:
            for ent in row:
                for _, c in ent:
                    den = den * c.denominator // gcd(den, c.denominator)
        self.Dn = den
        self.tab = [[[(k, int(c * den)) for k, c in ent] for ent in row] for row in tab]
        self.ftab = tab
        self.zero = ([0] * D, 1)
        self.one = ([1] + [0] * (D - 1), 1)

    def _norm(self, nums, den):
        q = gcd(den, *nums)
        if q != 1:
            nums = [x // q for x in nums]
            den //= q
        if not any(nums):
            return ([0] * self.D, 1)
        return (nums, den)

    def from_vec(self, v):
        den = 1
        for x in v:
            den = den * Fraction(x).denominator // gcd(den, Fraction(x).denominator)
        return self._norm([int(Fraction(x) * den) for x in v], den)

    def to_vec(self, a):
        return [Fraction(x, a[1]) for x in a[0]]

    def from_rational(self, q):
        return self.from_vec([Fraction(q)] + [0] * (self.D - 1))

    def is_zero(self, a):
        return not any(a[0])

    def add(self, a, b):
        an, ad = a
        bn, bd = b
        if ad == bd:
            return self._norm([x + y for x, y in zip(an, bn)], ad)
        return self._norm([x * bd + y * ad for x, y in zip(an, bn)], ad * bd)

    def sub(self, a, b):
        an, ad = a
        bn, bd = b
        if ad == bd:
            return self._norm([x - y for x, y in zip(an, bn)], ad)
        return self._norm([x * bd - y * ad for x, y in zip(an, bn)], ad * bd)

    def mul(self, a, b):
        an, ad = a
        bn, bd = b
        r = [0] * self.D
        tab = self.tab
        for i, x in enumerate(an):
            if x:
                ti = tab[i]
                for j, y in enumerate(bn):
                    if y:
                        xy = x * y
                        for k, c in ti[j]:
                            r[k] += xy * c
        return self._norm(r, ad * bd * self.Dn)

    def _mul_raw(self, a, b):
        an, ad = a
        bn, bd = b
        r = [0] * self.D
        tab = self.tab
        for i, x in enumerate(an):
            if x:
                ti = tab[i]
                for j, y in enumerate(bn):
                    if y:
                        xy = x * y
                        for k, c in ti[j]:
                            r[k] += xy * c
        return r, ad * bd * self.Dn

    def dot(self, pairs):
        raws = [self._mul_raw(x, y) for x, y in pairs]
        if not raws:
            return self.zero
        L = 1
        for _, den in raws:
            L = L * den // gcd(L, den)
        acc = [0] * self.D
        for nums, den in raws:
            f = L // den
            for i, x in enumerate(nums):
                if x:
                    acc[i] += x * f
        return self._norm(acc, L)

    def inv_or_split(self, a):
        if self.is_zero(a):
            raise ZeroDivisionError('inverse of zero')
        D = self.D
        av = self.to_vec(a)
        # column j of M = a * e_j
        cols = []
        for j in range(D):
            e = [Fraction(0)] * D
            e[j] = Fraction(1)
            cols.append(_fvec_mul(av, e, self.ftab, D))
        M = [[cols[j][i] for j in range(D)] + [Fraction(1 if i == 0 else 0)] for i in range(D)]
        for col in range(D):
            piv = next((r for r in range(col, D) if M[r][col] != 0), None)
            if piv is None:
                raise NotUnit('a nonzero element of the tower algebra is a zero divisor: the algebra is not a field')
            M[col], M[piv] = M[piv], M[col]
            f = M[col][col]
            M[col] = [x / f for x in M[col]]
            for r in range(D):
                if r != col and M[r][col] != 0:
                    g = M[r][col]
                    M[r] = [x - g * y for x, y in zip(M[r], M[col])]
        return self.from_vec([M[i][D] for i in range(D)])

    def from_polydict(self, pd, gens_elems, cache):
        acc = self.zero
        for e, c in pd.items():
            if e not in cache:
                v = self.one
                for g, k in zip(gens_elems, e):
                    for _ in range(k):
                        v = self.mul(v, g)
                cache[e] = v
            acc = self.add(acc, self.mul(self.from_rational(c), cache[e]))
        return acc

    def tostr(self, a, digits=60):
        nums, den = a
        nz = sum(1 for x in nums if x)
        h = max(len(str(abs(x))) for x in nums)
        return '<element of the tower algebra: %d nonzero coordinates, numerators up to %d digits, denominator %d ' \
               'digits>' % (nz, h, len(str(den)))
