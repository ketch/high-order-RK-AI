"""Independent check (p2f checker) of the tower description and the real points of the
13-stage order-9 witness in data/moenius13_order9_tower.json.

Written from scratch; does not use verify_moenius13.py or the p2f_* scripts.
Run from the repository root:  python3 lean/scripts/check_p2f_tower.py
Parts:
  1. tower description (degrees, which coordinates are rational, u + v y form, c3 = t, c12 = y)
  2. real roots of F (exact Sturm isolation over Q), sign of D = P1^2 + 4 P0 on each interval
  3. order conditions at every real point (t0, y0), mpmath with 80 digits, for all rooted trees
     of order <= 9 (generated here, nonplanar: 486), plus the plane-tree count 2056
"""
import json, sys, time
from fractions import Fraction as Fr
import sympy as sp
import mpmath as mp

T0 = time.time()
d = json.load(open('data/moenius13_order9_tower.json'))
S = d['system']; T = d['tower']
s = S['s']; p = S['p']
t, y = sp.symbols('t y')

def poly(cs):  # ascending coefficients (as checked below by c3 = t)
    return sum((sp.Rational(c) * t**i for i, c in enumerate(cs)), sp.Integer(0))

F = sp.Poly(poly(T['F']), t)
P0 = sp.Poly(poly(T['P0']), t)
P1 = sp.Poly(poly(T['P1']), t)
print('== 1. tower')
print('deg F =', F.degree(), ' deg P0 =', P0.degree(), ' deg P1 =', P1.degree())
Fi = [int(c) for c in T['F']]
assert all(Fr(c).denominator == 1 for c in T['F'])
print('F integer coefficients; max digits =', max(len(str(abs(c))) for c in Fi),
      '; leading coeff F8 =', '%.6e' % float(Fi[-1]), '(%d digits)' % len(str(Fi[-1])))
print('F squarefree:', sp.degree(sp.gcd(F, F.diff(t))) == 0,
      '; F irreducible over Q:', sp.Poly(F, t).is_irreducible)
nd = lambda cs: (max(len(str(abs(Fr(c).numerator))) for c in cs),
                 max(len(str(Fr(c).denominator)) for c in cs))
print('P0 (num, den) digits:', nd(T['P0']), ' P1:', nd(T['P1']))

fixed = S['fixed']; free = S['free']
print('fixed:', len(fixed), {k: v for k, v in fixed.items() if v != '0'}, 'zeros:',
      sorted(k for k, v in fixed.items() if v == '0'))
print('free:', len(free), '; uv entries:', len(T['uv']))
assert set(free) == set(T['uv']) and not (set(free) & set(fixed))
allnames = [f'a{i},{j}' for i in range(2, s + 1) for j in range(1, i)] + [f'b{i}' for i in range(1, s + 1)]
assert len(allnames) == 91 and set(allnames) == set(free) | set(fixed)

# reduction in R = Q[t,y]/(F, y^2 - P1 y - P0)
def red(e):
    ex = sp.expand(e)
    while sp.Poly(ex, y).degree() >= 2:
        ex = sp.expand(sp.rem(sp.Poly(ex, y), sp.Poly(y**2 - P1.as_expr() * y - P0.as_expr(), y)).as_expr())
    py = sp.Poly(ex, y)
    c0 = py.coeff_monomial(1); c1 = py.coeff_monomial(y)
    c0 = sp.rem(sp.Poly(c0, t), F).as_expr() if c0 != 0 else 0
    c1 = sp.rem(sp.Poly(c1, t), F).as_expr() if c1 != 0 else 0
    return sp.expand(c0), sp.expand(c1)

ent = {}
nv0 = 0; maxdeg = 0
for k, (u, v) in T['uv'].items():
    U = poly(u); V = poly(v)
    if V == 0: nv0 += 1
    maxdeg = max(maxdeg, len(u) - 1, len(v) - 1)
    ent[k] = U + V * y
for k, v in fixed.items():
    ent[k] = sp.Rational(v)
print('entries with v = 0:', nv0, '; max coefficient-list length - 1 (degree bound):', maxdeg)
nzA = sum(1 for k in allnames if k[0] == 'a' and ent[k] != 0)
nzb = sum(1 for k in allnames if k[0] == 'b' and ent[k] != 0)
print('nonzero entries of A:', nzA, '/ 78; nonzero weights:', nzb, '/ 13')
c = {i: sum((ent[f'a{i},{j}'] for j in range(1, i)), sp.Integer(0)) for i in range(2, s + 1)}
print('c3 reduced =', red(c[3]), ' (expect (t, 0))')
print('c12 reduced =', red(c[12]), ' (expect (0, 1))')
print('c2 =', c[2])
assert red(c[3]) == (t, 0) and red(c[12]) == (0, 1)

# ---------- 2. real roots
print('== 2. real roots of F')
mp.mp.dps = 120
ivs = sp.Poly(F, t).intervals()   # exact isolating intervals (rational endpoints)
print('number of real roots:', len(ivs))
D = sp.Poly(P1.as_expr()**2 + 4 * P0.as_expr(), t)
Fexpr = F.as_expr()
roots = []
for (a, b), m in ivs:
    assert m == 1
    # refine with exact bisection to width 2^-80
    a = sp.Rational(a); b = sp.Rational(b)
    fa = F.eval(a); fb = F.eval(b)
    if fa == 0 or fb == 0:
        raise SystemExit('root at endpoint')
    assert fa * fb < 0
    while b - a > sp.Rational(1, 2**80):
        mid = (a + b) / 2
        fm = F.eval(mid)
        assert fm != 0
        if fa * fm < 0: b, fb = mid, fm
        else: a, fa = mid, fm
    # lower bound of D on [a,b] (0 <= a): termwise bound with exact rationals
    assert a >= 0
    lb = sum(((cf * a**k) if cf >= 0 else (cf * b**k)) for (k,), cf in D.terms())
    # continue exact bisection (integer arithmetic on dyadic points) to width 2^-320
    lo_, hi_ = Fr(a.p, a.q), Fr(b.p, b.q)
    Fev = lambda x: sum(c_ * x**k for k, c_ in enumerate(Fi))
    slo = Fev(lo_) > 0
    while hi_ - lo_ > Fr(1, 2**320):
        mid = (lo_ + hi_) / 2
        fm = Fev(mid); assert fm != 0
        if (fm > 0) == slo: lo_ = mid
        else: hi_ = mid
    t0 = mp.mpf(lo_.numerator) / lo_.denominator
    assert mp.mpf(a.p) / a.q <= t0 <= mp.mpf(b.p) / b.q
    Dv = D.eval(sp.Float(str(t0), 110))
    print('  root t0 = %s  interval width 2^-80  D(t0) = %s  termwise LB on interval = %.4g'
          % (mp.nstr(t0, 15), sp.N(Dv, 8), float(lb)))
    assert lb > 0
    roots.append(t0)

# ---------- 3. trees and order conditions
print('== 3. order conditions')
# nonplanar rooted trees as sorted tuples of children (canonical form)
from functools import lru_cache
from itertools import combinations_with_replacement
trees = {1: [()]}
for n in range(2, p + 1):
    out = set()
    # partitions of n-1 into multiset of subtrees
    def gen(rem, maxkey, acc):
        if rem == 0:
            out.add(tuple(sorted(acc))); return
        for k in range(1, rem + 1):
            for tr in trees[k]:
                key = (k, tr)
                if maxkey is None or key <= maxkey:
                    gen(rem - k, key, acc + [tr])
    gen(n - 1, None, [])
    trees[n] = sorted(out)
cnt = [len(trees[n]) for n in range(1, p + 1)]
print('nonplanar trees per order:', cnt, 'total', sum(cnt))
assert cnt == [1, 1, 2, 4, 9, 20, 48, 115, 286]

# plane trees as in Lean: RTree.node (List RTree); order = 1 + sum of child orders
@lru_cache(None)
def plane(n):  # number of RTree values of order n
    if n == 1: return 1
    return forests(n - 1)
@lru_cache(None)
def forests(m):  # number of List RTree with orderL = m
    if m == 0: return 1
    return sum(plane(k) * forests(m - k) for k in range(1, m + 1))
pc = [plane(n) for n in range(1, p + 1)]
print('RTree values per order (Lean def):', pc, 'total', sum(pc))
assert sum(pc) == 2056

def order(tr): return 1 + sum(order(c) for c in tr)
def gamma(tr):
    g = order(tr)
    for c_ in tr: g *= gamma(c_)
    return g

def tableau_at(t0, y0):
    sub = lambda e: mp.mpf(0) if e == 0 else (
        mp.mpf(0) + sum(mp.mpf(Fr(str(cf)).numerator) / Fr(str(cf)).denominator * t0**i * y0**j
                        for (j, i), cf in sp.Poly(e, y, t).terms()))
    A = mp.matrix(s, s); b = [mp.mpf(0)] * s
    for i in range(2, s + 1):
        for j in range(1, i):
            A[i - 1, j - 1] = sub(sp.sympify(ent[f'a{i},{j}']))
    for i in range(1, s + 1):
        b[i - 1] = sub(sp.sympify(ent[f'b{i}']))
    return A, b

def check_point(t0, y0):
    A, b = tableau_at(t0, y0)
    memo = {}
    def phi(tr):
        if tr in memo: return memo[tr]
        v = [mp.mpf(1)] * s
        for ch in tr:
            w = phi(ch)
            Aw = [mp.fsum(A[i, j] * w[j] for j in range(i)) for i in range(s)]
            v = [v[i] * Aw[i] for i in range(s)]
        memo[tr] = v; return v
    worst = mp.mpf(0)
    for n in range(1, p + 1):
        for tr in trees[n]:
            r = mp.fsum(b[i] * phi(tr)[i] for i in range(s)) - mp.mpf(1) / gamma(tr)
            worst = max(worst, abs(r))
    # order 10 bushy tree and a control
    bush = tuple([()] * 9)
    r10 = mp.fsum(b[i] * phi(bush)[i] for i in range(s)) - mp.mpf(1) / gamma(bush)
    return worst, r10, A, b

mp.mp.dps = 120
npts = 0
for t0 in roots:
    p0 = mp.polyval([mp.mpf(Fr(c).numerator) / Fr(c).denominator for c in T['P0'][::-1]], t0)
    p1 = mp.polyval([mp.mpf(Fr(c).numerator) / Fr(c).denominator for c in T['P1'][::-1]], t0)
    Dn = p1**2 + 4 * p0
    for sg in (+1, -1):
        y0 = (p1 + sg * mp.sqrt(Dn)) / 2
        worst, r10, A, b = check_point(t0, y0)
        npts += 1
        print('  t0=%s y0=%s  max|res| (486 trees) = %s  bushy order-10 res = %s'
              % (mp.nstr(t0, 12), mp.nstr(y0, 12), mp.nstr(worst, 3), mp.nstr(r10, 3)))
        assert worst < mp.mpf(10)**-70
# control: perturb a13,12 at the first point
t0 = roots[0]
print('points checked:', npts)
print('elapsed %.1f s' % (time.time() - T0))

# negative control: perturb a13,12 by 1e-30 at the first point; residuals must become large
t0 = roots[0]
p0 = mp.polyval([mp.mpf(Fr(c).numerator) / Fr(c).denominator for c in T['P0'][::-1]], t0)
p1 = mp.polyval([mp.mpf(Fr(c).numerator) / Fr(c).denominator for c in T['P1'][::-1]], t0)
y0 = (p1 + mp.sqrt(p1**2 + 4 * p0)) / 2
ent['a13,12'] = ent['a13,12'] + sp.Rational(1, 10**30)
worst, r10, A, b = check_point(t0, y0)
print('control (a13,12 + 1e-30): max|res| =', mp.nstr(worst, 3))
assert worst > mp.mpf(10)**-40
print('total elapsed %.1f s' % (time.time() - T0))

# distinct (Phi, gamma) values per order at the first real point (numerical, 60-digit keys);
# also: is the same Phi ever paired with two different densities?
ent['a13,12'] = ent['a13,12'] - sp.Rational(1, 10**30)
A, b = tableau_at(t0, y0)
memo = {}
def phi2(tr):
    if tr in memo: return memo[tr]
    v = [mp.mpf(1)] * s
    for ch in tr:
        w = phi2(ch)
        Aw = [mp.fsum(A[i, j] * w[j] for j in range(i)) for i in range(s)]
        v = [v[i] * Aw[i] for i in range(s)]
    memo[tr] = v; return v
dist = []
for n in range(1, p + 1):
    keys = {}; clash = 0
    for tr in trees[n]:
        k = tuple(mp.nstr(x, 60) for x in phi2(tr))
        g = gamma(tr)
        if k in keys and keys[k] != g: clash += 1
        keys.setdefault(k, g)
    dist.append(len({(k, g) for k, g in keys.items()}))
    if clash: print('  order', n, ': same Phi with different gamma:', clash)
print('distinct Phi vectors per order at t0=%s:' % mp.nstr(t0, 8), dist, 'sum orders 1-8 =', sum(dist[:8]))
