"""The eight opening tests at the right end (sec:aa-tests of sec4_aa_ranks.tex), modulo a prime,
at a degree-one place of an orbit, and the Macaulay-matrix certificate (lem:place, lem:macaulay).

Right end (reflected time, physical units): quintic v = g (the partner), psi = J f (left time).
Nodes as points of P^1: xi = (x0:x1), zeta = (z0:z1), X = (X0:X1); (t - node) -> (n1 t - n0),
(t - xi/2) -> (2 x1 t - x0).  q = t^2 (t-xi)^2 (opening I), t (t-xi)(t-xi/2)(t-zeta) (opening II);
h = J q (state alpha), (t - X) q (state beta).
[p] = image of p in V_6 / S_v, S_v = span{v, t v, J v}, coordinates = 4x4 minors with a pivot set of
three rows of (v, tv, Jv) whose 3x3 minor is nonzero mod p.
 (T1) 3x3 minors of ([h],[th],[Jh]) and, in state beta, [J^2 q]
 (T2) F4: [Jh] = 0
 (T3) F2: 2x2 minors of ([h],[th]) and <J^2 h, psi> = 0
 (T4) opening II: (xi^5 v(zeta) - zeta^3 (6 zeta^2 - 15 zeta xi + 10 xi^2) v(xi)) / (xi zeta (zeta - xi)),
      bihomogenized in bidegree (5,3).
A test is certified if its Macaulay matrix in some multidegree D has full column rank mod p.
"""
import itertools
from math import factorial
import sympy as sp
import flint

VARS = ('x0', 'x1', 'z0', 'z1', 'X0', 'X1')
GROUPS = {'x': (0, 1), 'z': (2, 3), 'X': (4, 5)}

# E_i(xi, zeta) over Q, i = 1..5
_xs, _zs = sp.symbols('xi zeta')
E_COEF = {}
for i in range(1, 6):
    num = sp.expand(_xs ** 5 * _zs ** i - _zs ** 3 * (6 * _zs ** 2 - 15 * _zs * _xs + 10 * _xs ** 2) * _xs ** i)
    q, r = sp.div(sp.Poly(num, _xs, _zs), sp.Poly(_xs * _zs * (_zs - _xs), _xs, _zs))
    assert r.is_zero
    assert q.degree(_xs) <= 5 and q.degree(_zs) <= 3
    E_COEF[i] = {(a, c): co for (a, c), co in q.terms()}


class Field:
    def __init__(self, p):
        self.p = p
        self.ctx = flint.nmod_mpoly_ctx.get(VARS, modulus=p)
        self.g = self.ctx.gens()
        self.one = self.ctx.from_dict({(0,) * 6: 1})
        self.zero = self.ctx.from_dict({})
        self.fact = [factorial(i) % p for i in range(40)]

    def inv(self, a):
        a %= self.p
        assert a != 0
        return pow(a, self.p - 2, self.p)

    def q2p(self, r):
        r = sp.Rational(r)
        return int(r.p) * self.inv(int(r.q)) % self.p

    def c(self, n):
        return self.one * (n % self.p)

    # polynomials in t: lists of length 8 of mpolys
    def tconst(self, coeffs):
        P = [self.zero] * 8
        for i, cf in enumerate(coeffs):
            P[i] = self.c(cf)
        return P

    def mul_lin(self, P, c1, c0):
        """P * (c1 t - c0)"""
        R = [self.zero] * 8
        for i in range(8):
            if not P[i].is_zero():
                R[i] = R[i] - c0 * P[i]
                assert i + 1 < 8 or P[i].is_zero()
                R[i + 1] = R[i + 1] + c1 * P[i]
        return R

    def tmul(self, P):
        assert P[7].is_zero()
        return [self.zero] + P[:7]

    def J(self, P):
        assert P[7].is_zero()
        R = [self.zero] * 8
        for i in range(7):
            if not P[i].is_zero():
                R[i + 1] = P[i] * self.inv(i + 1)
        return R

    def pair_num(self, i, j):
        return self.fact[i] * self.fact[j] * self.inv(self.fact[i + j + 1]) % self.p


def multideg(F, poly):
    """multidegree (dx, dz, dX) of a multihomogeneous mpoly; asserts homogeneity"""
    ds = set()
    for mon in poly.monoms():
        ds.add((mon[0] + mon[1], mon[2] + mon[3], mon[4] + mon[5]))
    assert len(ds) == 1, 'not multihomogeneous: %s' % ds
    return ds.pop()


def monomials(D, groups):
    """all monomials (exponent tuples of length 6) of multidegree D on the given groups"""
    ranges = []
    for gname, dg in zip(('x', 'z', 'X'), D):
        if gname in groups:
            ranges.append([(k, dg - k) for k in range(dg + 1)])
        else:
            assert dg == 0
            ranges.append([(0, 0)])
    out = []
    for a, bb, cc in itertools.product(*ranges):
        out.append(a + bb + cc)
    return out


def macaulay_rank(F, gens, D, groups):
    cols = monomials(D, groups)
    cidx = {m: i for i, m in enumerate(cols)}
    rows = []
    for g in gens:
        d = multideg(F, g)
        if any(dd > DD for dd, DD in zip(d, D)):
            continue
        comp = tuple(DD - dd for dd, DD in zip(d, D))
        gd = g.to_dict()
        for mon in monomials(comp, groups):
            row = {}
            for gm, cf in gd.items():
                key = tuple(a + b_ for a, b_ in zip(gm, mon))
                row[cidx[key]] = int(cf)
            rows.append(row)
    if not rows:
        return 0, len(cols), 0
    Mt = flint.nmod_mat(len(rows), len(cols), F.p)
    for i, row in enumerate(rows):
        for j, v in row.items():
            Mt[i, j] = v
    return Mt.rank(), len(cols), len(rows)


def find_full_rank(F, gens, groups, cap=12):
    """search multidegrees D (by increasing total) for full column rank; returns (D, rank, ncols, nrows) or None"""
    gens = [g for g in gens if not g.is_zero()]
    if not gens:
        return None
    degs = [multideg(F, g) for g in gens]
    lo = tuple(min(d[k] for d in degs) for k in range(3))
    active = [k for k, gname in enumerate(('x', 'z', 'X')) if gname in groups]
    cands = []
    for D in itertools.product(*[range(lo[k], cap + 1) if k in active else [0] for k in range(3)]):
        cands.append(D)
    cands.sort(key=lambda D: (sum(D), D))
    for D in cands:
        rk, nc, nr = macaulay_rank(F, gens, D, groups)
        if rk == nc:
            return D, rk, nc, nr
    return None


def bracket_map(F, v):
    """v: list of 6 ints (coeffs of t^0..t^5, v[0]=0).  Returns (pivots, ell) where ell[k] is a dict
    row -> coefficient (mod p) giving [p]_k = sum ell[k][r] * p_r (r = t-degree 1..6)."""
    p = F.p
    vt = [0] + [v[i - 1] if i >= 1 else 0 for i in range(1, 7)]       # t*v (degrees 0..6)
    vv = [v[i] if i < 6 else 0 for i in range(7)]
    Jv = [0] + [v[i - 1] * F.inv(i) % p for i in range(1, 7)]
    Bm = [[vv[d] % p, vt[d] % p, Jv[d] % p] for d in range(1, 7)]     # rows = degrees 1..6
    piv = None
    for P3 in itertools.combinations(range(6), 3):
        M3 = flint.nmod_mat([Bm[r] for r in P3], p)
        if M3.det() != 0:
            piv = P3
            break
    assert piv is not None, 'v, tv, Jv dependent mod p'
    others = [r for r in range(6) if r not in piv]
    ell = []
    for k in others:
        rows = list(piv) + [k]
        # det [B_rows | p_rows] expanded along the last column: sum_r (-1)^(pos+3) * minor * p_r
        coeffs = {}
        for pos, rr in enumerate(rows):
            sub = [Bm[q] for q in rows if q != rr]
            m3 = int(flint.nmod_mat(sub, p).det())
            sign = (-1) ** (pos + 3)
            coeffs[rr + 1] = (sign * m3) % p          # key = t-degree
        ell.append(coeffs)
    return piv, ell


def bracket(F, ell, P):
    return [sum((P[d] * c for d, c in co.items()), F.zero) for co in ell]


def det3(c1, c2, c3):
    return (c1[0] * (c2[1] * c3[2] - c2[2] * c3[1]) - c2[0] * (c1[1] * c3[2] - c1[2] * c3[1])
            + c3[0] * (c1[1] * c2[2] - c1[2] * c2[1]))


def build_tests(F, v, psi):
    """v: coefficients of g (t^0..t^5), psi: coefficients of J f (t^0..t^7), ints mod p.
    Returns dict name -> (generators, groups)."""
    x0, x1, z0, z1, X0, X1 = F.g
    piv, ell = bracket_map(F, v)
    # sanity: [v] = [tv] = [Jv] = 0
    vP = F.tconst(v + [0] * (8 - len(v)))
    for Q in (vP, F.tmul(vP), F.J(vP)):
        assert all(e.is_zero() for e in bracket(F, ell, Q))
    tests = {}
    for opening in ('I', 'II'):
        tq = F.tconst([0, 1])                     # t
        if opening == 'I':
            q = F.tmul(F.mul_lin(F.mul_lin(tq, x1, x0), x1, x0))
        else:
            q = F.mul_lin(F.mul_lin(F.mul_lin(tq, x1, x0), F.c(2) * x1, x0), z1, z0)
        for state in ('a', 'b'):
            h = F.J(q) if state == 'a' else F.mul_lin(q, X1, X0)
            bh, bth, bJh = bracket(F, ell, h), bracket(F, ell, F.tmul(h)), bracket(F, ell, F.J(h))
            T1 = [det3(bh, bth, bJh)]
            if state == 'b':
                bJ2q = bracket(F, ell, F.J(F.J(q)))
                cols = [bh, bth, bJh, bJ2q]
                T1 = [det3(*[cols[i] for i in tr]) for tr in itertools.combinations(range(4), 3)]
            T4 = []
            if opening == 'II':
                E = F.zero
                for i in range(1, 6):
                    if v[i] % F.p == 0:
                        continue
                    for (a, cc), co in E_COEF[i].items():
                        E = E + (v[i] * F.q2p(co)) * x0 ** a * x1 ** (5 - a) * z0 ** cc * z1 ** (3 - cc)
                T4 = [E]
            groups = ['x'] + (['z'] if opening == 'II' else []) + (['X'] if state == 'b' else [])
            # F4
            tests['%s%s F4' % (opening, state)] = (T1 + bJh + T4, groups)
            # F2
            mins = [bh[i] * bth[j] - bh[j] * bth[i] for i, j in ((0, 1), (0, 2), (1, 2))]
            J2h = F.J(F.J(h))
            pr = F.zero
            for i in range(8):
                if J2h[i].is_zero():
                    continue
                for j in range(len(psi)):
                    if psi[j] % F.p:
                        pr = pr + J2h[i] * (psi[j] * F.pair_num(i, j))
            tests['%s%s F2' % (opening, state)] = (T1 + mins + [pr] + T4, groups)
    return tests


def run_tests(F, v, psi, cap=12, verbose=None):
    res = {}
    for name, (gens, groups) in build_tests(F, v, psi).items():
        out = find_full_rank(F, gens, groups, cap=cap)
        res[name] = out
        if verbose:
            verbose('    %-7s %s' % (name, 'D=%s rank %d = cols, rows %d' % (out[0], out[1], out[3]) if out else 'NOT CERTIFIED up to cap %d' % cap))
    return res
