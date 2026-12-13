"""Task 1, part 1: rebuild the opening planes (h, q) of the ten charts from the README
definitions and compare with cgpt/order14-24/interior/openings.json (used only as data).

Definitions (interior/README.md, "The opening equations common to the branches"):
  q4 = t^2 (t-1)^2 (I),  t (t-1)(t-1/2)(t-k) (II)
  stage-seven moments F_j = j + d[j=1] (I),  k^j - k^3(6k^2-15k+10) (II)
  alpha: N_1 = b, N_{j+1} = (j+1) F_j; rows F, (j F_j), N on t^1..t^5; h = J q4
  beta : A_1=1, P_1=0, A_{j+1}=x A_j, P_{j+1}=x P_j+F_j; e=A(J^2 q4), p=P(J^2 q4);
         N = u A + v P with u e + v p = 0; ordinary chart [u:v]=[p:-e]; rows F, N, NJ
         with (NJ)_j = N_{j+1}/(j+1); h = (t-x) q4.
  q = raw signed 3x3 cofactor vector of the first four columns divided by its polynomial gcd.
Exceptional II-beta charts: (k,x) = (3/2,2), (5/6,0), (k,5-3k) with 9k^2-23k+15=0,
  [u:v] = [b:1] (affine) or [1:b] (reciprocal).
"""
import json, sys, random
import sympy as sp
from common import *

ROOT = sys.argv[1] if len(sys.argv) > 1 else '../../../cgpt/order14-24/interior'
t, a, b = sp.symbols('t a b')


def moments(poly, seq):
    """apply a moment sequence seq (dict j -> value) to a polynomial in t (no constant term)"""
    P = sp.Poly(sp.expand(poly), t)
    s = 0
    for (e,), c in zip(P.monoms(), P.coeffs()):
        assert e >= 1
        s += c * seq[e]
    return sp.expand(s)


def chart_data(state, exc=None):
    """return (rows (3 x 5 list), h, extra info) in variables a, b"""
    if state in ('Ia', 'Ib'):
        q4 = t**2 * (t - 1)**2
    if state in ('Ia', 'IIa'):
        if state == 'Ia':
            d = a
            F = {j: j + (d if j == 1 else 0) for j in range(1, 7)}
            q4 = t**2 * (t - 1)**2
        else:
            k = a
            q4 = t * (t - 1) * (t - sp.Rational(1, 2)) * (t - k)
            F = {j: k**j - k**3 * (6 * k**2 - 15 * k + 10) for j in range(1, 7)}
        N = {1: b}
        for j in range(1, 6):
            N[j + 1] = (j + 1) * F[j]
        rows = [[F[j] for j in range(1, 6)], [j * F[j] for j in range(1, 6)], [N[j] for j in range(1, 6)]]
        h = J(q4, t)
        return rows, sp.expand(h)
    # beta
    if state == 'Ib':
        x, d = a, b
        F = {j: j + (d if j == 1 else 0) for j in range(1, 7)}
        q4 = t**2 * (t - 1)**2
    else:
        if exc is None:
            k, x = a, b
        else:
            k, x = exc['k'], exc['x']
        F = {j: k**j - k**3 * (6 * k**2 - 15 * k + 10) for j in range(1, 7)}
        q4 = t * (t - 1) * (t - sp.Rational(1, 2)) * (t - k)
    A = {1: sp.Integer(1)}
    P = {1: sp.Integer(0)}
    for j in range(1, 7):
        A[j + 1] = sp.expand(x * A[j])
        P[j + 1] = sp.expand(x * P[j] + F[j])
    J2q = J(J(q4, t), t)
    e = moments(J2q, A)
    p = moments(J2q, P)
    if exc is None:
        u, v = p, -e
    elif exc['uv'] == 'affine':
        u, v = b, 1
    else:
        u, v = 1, b
    N = {j: sp.expand(u * A[j] + v * P[j]) for j in range(1, 8)}
    rows = [[F[j] for j in range(1, 6)], [N[j] for j in range(1, 6)], [sp.expand(N[j + 1] / (j + 1)) for j in range(1, 6)]]
    h = sp.expand((t - x) * q4)
    return rows, h


def cofactor(rows):
    M = sp.Matrix(rows)[:, 0:4]
    raw = []
    for j in range(4):
        sub = M[:, [c for c in range(4) if c != j]]
        raw.append(sp.factor((-1) ** j * sub.det()))
    raw = [sp.expand(r) for r in raw]
    g = 0
    for r in raw:
        g = sp.gcd(g, r)
    q = [sp.cancel(r / g) for r in raw] + [sp.Integer(0)]
    return q, sp.factor(g), raw


def proportional(u, w, mod=None):
    """are coefficient vectors u, w proportional by a nonzero rational constant?"""
    ratio = None
    for x, y in zip(u, w):
        x = sp.expand(x); y = sp.expand(y)
        if x == 0 and y == 0:
            continue
        if x == 0 or y == 0:
            return None
        r = sp.cancel(x / y)
        if not r.is_number:
            return None
        if ratio is None:
            ratio = r
        elif sp.simplify(r - ratio) != 0:
            return None
    return ratio


def main():
    op = json.load(open(ROOT + '/openings.json'))
    exc = {
        4: dict(k=a, x=2, uv='affine', cond=2 * a - 3), 5: dict(k=a, x=2, uv='reciprocal', cond=2 * a - 3),
        6: dict(k=a, x=5 - 3 * a, uv='affine', cond=9 * a**2 - 23 * a + 15),
        7: dict(k=a, x=5 - 3 * a, uv='reciprocal', cond=9 * a**2 - 23 * a + 15),
        8: dict(k=a, x=0, uv='affine', cond=6 * a - 5), 9: dict(k=a, x=0, uv='reciprocal', cond=6 * a - 5),
    }
    allok = True
    for i, ch in enumerate(op):
        state = ch['state']
        rows, h = chart_data(state, exc.get(i))
        hl = tolist(h, t, 1, 5)
        q, g, raw = cofactor(rows)
        hj = [sp.sympify(s.replace('^', '**'), locals={'a': a, 'b': b}) for s in ch['h']]
        qj = [sp.sympify(s.replace('^', '**'), locals={'a': a, 'b': b}) for s in ch['q']]
        if i in exc:
            # exceptional: compare modulo the defining polynomial of a
            cond = exc[i]['cond']
            hok = all(sp.rem(sp.expand(x - y), cond, a) == 0 for x, y in zip(hl, hj))
            # q up to a constant: check all 2x2 minors of [q, qj] vanish mod cond
            qok = all(sp.rem(sp.expand(q[r] * qj[s] - q[s] * qj[r]), cond, a) == 0
                      for r in range(5) for s in range(5)) and any(sp.rem(sp.expand(x), cond, a) != 0 for x in qj)
            # also check rows kill q and h modulo cond
            kill = all(sp.rem(sp.expand(sum(rw[j] * vec[j] for j in range(5))), cond, a) == 0
                       for rw in rows for vec in (hl, q))
            ratio = 'mod cond'
        else:
            hok = all(sp.expand(x - y) == 0 for x, y in zip(hl, hj))
            ratio = proportional(q, qj)
            qok = ratio is not None
            kill = all(sp.expand(sum(rw[j] * vec[j] for j in range(5))) == 0 for rw in rows for vec in (hl, q))
        print('chart %d %-4s %-10s h match %s  q proportional %s (ratio %s)  rows kill h,q %s  content %s'
              % (i, state, ch['chart'], hok, qok, ratio, kill, g))
        allok &= hok and qok and kill
    print('ALL CHARTS MATCH' if allok else 'MISMATCH')


if __name__ == '__main__':
    main()
