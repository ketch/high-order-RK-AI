"""Controls for gen8.py (exact, over Q).
(1) The order conditions written by gen8.build vanish at the exact 8-stage order-8 methods of Hairer 1977 (Table 7)
    and Dormand-El-Mikkawy-Prince 1987b (corrected), both for 'lin' and 'full'; and the flags that hold there
    (bhat0, START, END) give polynomials that vanish there too.  Prints which of bhat0/START/END hold.
(2) Each structure flag (FF, TF, ROWS, ROWSE<i>, START, END) is compared at a random rational point with an
    independent direct computation (Fractions): every generated polynomial must equal a positive integer times the
    corresponding expected value (same order, no polynomial lost).
Usage: python3 ctrl8.py"""
import random
from fractions import Fraction as Fr
import sympy as sp
import gen8

BASE = '../methods_known/'


def read(fn):
    A, c, d, b = {}, {}, {}, {}
    for line in open(fn):
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        if f[0] == 'a':
            A[(int(f[1]), int(f[2]))] = Fr(f[3])
        else:
            {'c': c, 'd': d, 'b': b}[f[0]][int(f[1])] = Fr(f[2])
    return A, c, d, b


def point(A, c, d, b):
    x = {}
    for (i, j), v in A.items():
        x[sp.Symbol(f'a{i}_{j}')] = sp.Rational(v.numerator, v.denominator)
    for nm, D in (('c', c), ('d', d), ('b', b)):
        for i, v in D.items():
            x[sp.Symbol(f'{nm}{i}')] = sp.Rational(v.numerator, v.denominator)
    return x


def evalP(P, vars_, x):
    return P.as_expr().subs({v: x.get(v, sp.Integer(0)) for v in vars_})


if __name__ == '__main__':
    import sys
    ok = True
    for fn in ([] if 'flags' in sys.argv else ('hairer1977_o8_s8_table7.txt', 'dep1987b_rkn86_9fm_o8_s8_corrected.txt')):
        A, c, d, b = read(BASE + fn)
        n = len(c)
        x = point(A, c, d, b)
        for mode in ('lin', 'full'):
            vars_, polys, _ = gen8.build(8, n, mode, [])
            bad = [P for P in polys if evalP(P, vars_, x) != 0]
            print(f'{fn} {mode}: {len(polys)} polynomials, {len(bad)} nonzero at the method')
            ok &= not bad
        bh = all(b[i] == d[i] * (1 - c[i]) for i in c)
        st = c[1] == 0 and all(sum(A.get((i, j), 0) for j in range(1, i)) == c[i] ** 2 / 2 for i in c)
        en = c[n] == 1 and all(sum(d[i] * A.get((i, j), 0) for i in range(1, n + 1)) == d[j] * (1 - c[j]) ** 2 / 2 for j in c)
        print(f'   bhat0={bh} START={st} END={en}')
        fl = (['bhat0'] if bh else []) + (['START', 'c1=0'] if st else []) + (['END', f'c{n}=1'] if en and bh else [])
        vars_, polys, _ = gen8.build(8, n, 'lin', fl)
        nz = sum(evalP(P, vars_, x) != 0 for P in polys)
        print(f'   with flags {fl}: {len(polys)} polynomials, {nz} nonzero at the method')
        ok &= nz == 0

    # (2) structure flags against a direct computation at a random rational point
    random.seed(7)
    n = 7
    R = lambda: Fr(random.randint(-40, 40), random.randint(1, 9))
    A = {(i, j): R() for i in range(1, n + 1) for j in range(1, i)}
    c = {i: R() for i in range(1, n + 1)}
    d = {i: R() for i in range(1, n + 1)}
    lamv = R()
    x = point(A, c, d, {})
    x[sp.Symbol('lam')] = sp.Rational(lamv.numerator, lamv.denominator)
    Am = lambda i, j: A.get((i, j), Fr(0))
    Av = lambda v: {i: sum(Am(i, j) * v[j] for j in range(1, i)) for i in range(1, n + 1)}
    nu = lambda k: {i: Av({j: c[j] ** k for j in c})[i] - c[i] ** (k + 2) / ((k + 1) * (k + 2)) for i in c}
    pj = lambda j, t: ((1 - t) - (1 - t ** (j + 2)) / (j + 2)) / (j + 1)
    rhoj = lambda k: {j: sum(d[i] * c[i] ** k * Am(i, j) for i in c) - d[j] * pj(k, c[j]) for j in c}
    K = range(1, n + 1)
    expect = {
        'START': [Av({j: 1 for j in c})[i] - c[i] ** 2 / 2 for i in K],
        'END': [rhoj(0)[j] for j in K],
        'FF': [(c[k] - c[1]) * nu(0)[k] for k in K] + [nu(1)[k] - c[1] / 3 * nu(0)[k] for k in K],
        'TF': [(c[k] - c[2]) * nu(1)[k] for k in K] + [nu(2)[k] - c[2] / 2 * nu(1)[k] for k in K],
        'ROWS': [(c[k] - c[n]) * rhoj(0)[k] for k in K] + [(1 - c[n]) ** 2 * rhoj(1)[k] - 2 * pj(1, c[n]) * rhoj(0)[k] for k in K],
        'ROWSE3': [(c[k] - c[3]) * rhoj(1)[k] for k in K] + [rhoj(2)[k] - lamv * rhoj(1)[k] for k in K],
    }
    alv, bev, gav, dev = R(), R(), R(), R()
    for nm, val in (('al', alv), ('be', bev), ('ga', gav), ('de', dev)):
        x[sp.Symbol(nm)] = sp.Rational(val.numerator, val.denominator)
    rA = lambda r: {j: sum(r[i] * Am(i, j) for i in c) for j in c}
    for k0, tag in ((0, '4'), (1, '5')):
        v, w = nu(k0), rhoj(k0)
        Avv, wA = Av(v), rA(w)
        expect['C' + tag + 'a'] = [Avv[k] for k in K]
        expect['C' + tag + 'b'] = [nu(k0 + 2)[k] - alv * v[k] - bev * Avv[k] for k in K]
        expect['R' + tag + 'a'] = [wA[k] for k in K]
        expect['R' + tag + 'b'] = [rhoj(k0 + 2)[k] - gav * w[k] - dev * wA[k] for k in K]
    for fl, ev in expect.items():
        vars_, polys, _ = gen8.build(0, n, 'lin', [fl])
        vals = [Fr(str(evalP(P, vars_, x))) for P in polys]
        # every generated value is a positive integer multiple of an expected value, and every nonzero expected value
        # is a nonzero rational multiple of a generated value (expected entries that vanish identically, or are
        # proportional to others, are dropped by gen8)
        g1 = all(v != 0 and any(e != 0 and (v / e).denominator == 1 and v / e > 0 for e in ev) for v in vals)
        # each nonzero expected value must be proportional to a generated value with an integer-ratio match somewhere
        g2 = all(e == 0 or any(v != 0 and (v / e).denominator == 1 for v in vals) for e in ev)
        good = g1 and g2
        print(f'flag {fl}: {len(polys)} polynomials, expected {len(ev)} ({sum(e == 0 for e in ev)} zero at the point); '
              f'match up to positive integer factors: {good}')
        ok &= good
    print('ALL CONTROLS PASSED' if ok else 'CONTROL FAILURE')
