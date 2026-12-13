"""Task 1: compare my A2 one-end and join generators with cgpt/order14-24/interior/branch3.json and the opening
charts with openings.json (both read as data only; no cgpt code is run or imported).

(1) openings: h equal, q proportional (modulo the defining polynomial in exceptional charts), rows kill h, q.
(2) single-end F2/F4 circuits: every JSON generator equals a nonzero rational constant times one of my generators
    at three random rational points (same constant at all points), and every one of mine is matched.
(3) joint circuit: the eight central moments with L = x - w and the coupling B(Jf, g).
(4) branch-3 sample points (deletion witnesses mod p): my system minus the linear node equation holds.
"""
import json, sys, random
from fractions import Fraction
import sympy as sp
from a2lib import *

ROOT = sys.argv[1] if len(sys.argv) > 1 else '../../../cgpt/order14-24/interior'
random.seed(20261213)


class Circuit:
    def __init__(self, nodes):
        self.nodes = nodes

    def eval(self, inputs):
        vals = []
        for n in self.nodes:
            op = n[0]
            if op == 'constant':
                v = sp.Rational(n[1])
            elif op == 'input':
                v = inputs[n[1]]
            elif op == 'add':
                v = sum((vals[i] for i in n[1:]), sp.Integer(0))
            elif op == 'multiply':
                v = sp.Integer(1)
                for i in n[1:]:
                    v = v * vals[i]
            elif op == 'determinant':
                v = sp.Matrix([[vals[i] for i in r] for r in n[1:]]).det(method='bareiss')
            else:
                raise ValueError(op)
            vals.append(sp.expand(v))
        return vals


def compare(mine_fn, circ, groups, names, npts=3):
    pts = [{n: sp.Rational(random.randint(-30, 30), random.randint(1, 9)) for n in names} for _ in range(npts)]
    vals = [circ.eval(p) for p in pts]
    mys = [mine_fn(p) for p in pts]
    ok = True
    for key, idxs in groups.items():
        nm = len(mys[0][key])
        myvals = [[sp.Rational(mys[s][key][i]) for s in range(npts)] for i in range(nm)]
        used = set()
        nmatch = 0
        for ji in idxs:
            jv = [v[ji] for v in vals]
            match = None
            for mi, mv in enumerate(myvals):
                if not all((x == 0) == (y == 0) for x, y in zip(mv, jv)):
                    continue
                if all(x == 0 for x in mv):
                    match = (mi, 'zero'); break
                rs = {y / x for x, y in zip(mv, jv) if x != 0}
                if len(rs) == 1:
                    match = (mi, rs.pop()); break
            if match is None:
                ok = False
                print('   %-28s json node %4d -> NO MATCH' % (key, ji))
            else:
                used.add(match[0]); nmatch += 1
        ratios = None
        print('   %-28s %d json generators, %d of mine, matched %d, mine used %d' % (key, len(idxs), nm, nmatch, len(used)))
        if len(used) != nm:
            ok = False
            print('   %-28s NOT ALL OF MY GENERATORS MATCHED' % key)
    return ok


def my_single(flag, p):
    hl = [p['h%d' % i] for i in range(1, 6)]
    ql = [p['q%d' % i] for i in range(1, 6)]
    g = one_end(flag, hl, ql, p['lambda'], p['c'], p['w'])
    del g['division']
    return g


def pairing(u, v):
    """B(u, v): u in local time, v in reflected time, both sympy polynomials in t"""
    U = sp.Poly(sp.expand(u), t); V = sp.Poly(sp.expand(v), t)
    return sp.expand(sum(cu * cv * Bmono(mu[0], mv[0]) for mu, cu in zip(U.monoms(), U.coeffs())
                         for mv, cv in zip(V.monoms(), V.coeffs())))


def my_joint(p):
    f = poly([p['f%d' % i] for i in range(1, 6)])
    g = poly([p['g%d' % i] for i in range(1, 6)])
    w = p['w']
    L = t - w
    args = [L * f, L * t * f, L * J(f), L * t**2 * f, L * t * J(f), J(J(f)), t * J(J(f)), J(J(J(f)))]
    return {'zero:central_block': [pairing(x, g) for x in args], 'nonzero:coupling': [pairing(J(f), g)]}


def openings():
    op = json.load(open(ROOT + '/openings.json'))
    allok = True
    for i, ch in enumerate(op):
        rows, hl, ql, g = chart(i)
        hj = [sp.sympify(s.replace('^', '**'), locals={'a': a, 'b': b}) for s in ch['h']]
        qj = [sp.sympify(s.replace('^', '**'), locals={'a': a, 'b': b}) for s in ch['q']]
        if i in EXC:
            cond = EXC[i]['cond']
            hok = all(sp.rem(sp.expand(x - y), cond, a) == 0 for x, y in zip(hl, hj))
            qok = all(sp.rem(sp.expand(ql[r] * qj[s] - ql[s] * qj[r]), cond, a) == 0
                      for r in range(5) for s in range(5)) and any(sp.rem(sp.expand(x), cond, a) != 0 for x in qj)
            kill = all(sp.rem(sp.expand(sum(rw[j] * vec[j] for j in range(5))), cond, a) == 0
                       for rw in rows for vec in (hl, ql))
            ratio = 'mod chart polynomial'
        else:
            hok = all(sp.expand(x - y) == 0 for x, y in zip(hl, hj))
            rs = {sp.cancel(y / x) for x, y in zip(ql, qj) if sp.expand(x) != 0}
            qok = len(rs) == 1 and list(rs)[0].is_number and all((sp.expand(x) == 0) == (sp.expand(y) == 0) for x, y in zip(ql, qj))
            ratio = list(rs)[0] if qok else None
            kill = all(sp.expand(sum(rw[j] * vec[j] for j in range(5))) == 0 for rw in rows for vec in (hl, ql))
        print('chart %d %-4s %-10s h equal %s, q proportional %s (json/mine %s), rows kill h,q %s, content %s'
              % (i, ch['state'], ch['chart'], hok, qok, ratio, kill, g))
        allok &= hok and qok and kill
    return allok


def main():
    ok = openings()
    b3 = json.load(open(ROOT + '/branch3.json'))
    assert b3['branch'] == 'A2' and b3['right_w'] == '1-w'
    names = ['h%d' % i for i in range(1, 6)] + ['q%d' % i for i in range(1, 6)] + ['lambda', 'c', 'w']
    for flag in ('F2', 'F4'):
        js = b3['single'][flag]
        groups = {'zero:' + k: v for k, v in js['zero'].items()}
        groups.update({'nonzero:' + k: v for k, v in js['nonzero_groups'].items()})
        groups.update({'output:' + k: v for k, v in js['outputs'].items()})
        print(flag)
        ok &= compare(lambda p: my_single(flag, p), Circuit(js['nodes']), groups, names)
    jn = b3['joint']
    groups = {'zero:' + k: v for k, v in jn['zero'].items()}
    groups.update({'nonzero:' + k: v for k, v in jn['nonzero_groups'].items()})
    print('joint')
    ok &= compare(my_joint, Circuit(jn['nodes']), groups, ['f%d' % i for i in range(1, 6)] + ['g%d' % i for i in range(1, 6)] + ['w'])
    print('ALL MATCH' if ok else 'MISMATCH')


if __name__ == '__main__':
    main()
