"""Task 1, part 2: rebuild the branch-2 one-end systems (F2, F4) and the join from the README
definitions, and compare with cgpt/order14-24/interior/branch2.json by exact evaluation at random
rational points. Each JSON generator must equal a nonzero rational constant times one of my
generators (the same constant at all test points), and every one of my generators must be matched.
My generators are built with sympy from the README formulas after substituting the rational
point (exact arithmetic throughout).
"""
import json, sys, random
from itertools import combinations
from fractions import Fraction
import sympy as sp
from common import *

ROOT = sys.argv[1] if len(sys.argv) > 1 else '../../../cgpt/order14-24/interior'
t = sp.symbols('t')
random.seed(20261212)


def poly(cs):
    return sum(ci * t**(i + 1) for i, ci in enumerate(cs))


def minors(A, k):
    return [A[list(rs), :].det(method='bareiss') for rs in combinations(range(A.rows), k)]


def my_single(flag, p):
    h = poly([p['h%d' % i] for i in range(1, 6)]); q = poly([p['q%d' % i] for i in range(1, 6)])
    lam = p['lambda']; c = p['c']
    f = sp.expand(h + lam * q)
    gens = {}
    if flag == 'F2':
        A = sp.Matrix([tolist(x, t, 1, 6) for x in [h, q, t * h, t * q, J(f, t)]]).T
        gens['zero:opening'] = minors(A, 5)
    else:
        A = sp.Matrix([tolist(x, t, 1, 5) for x in [h, q, t * sp.diff(f, t)]]).T
        gens['zero:opening'] = minors(A, 3)
    Qc = Q2cols(f, t)
    A7 = sp.Matrix([tolist(x, t, 1, 7) for x in Qc + [J(J(q, t), t)]]).T
    gens['zero:second_integral'] = [A7.det(method='bareiss')]
    M = signed_normal(Qc, t)
    gens['zero:scale'] = [sum(KCOEF[j] * M[j] * c**j for j in range(7))]
    gens['zero:scale_derivative'] = [sum(j * KCOEF[j] * M[j] * c**(j - 1) for j in range(1, 7))]
    gens['nonzero:rank_six'] = M
    gens['nonzero:scale'] = [c]
    gens['nonzero:linear_term'] = [f.coeff(t, 1)]
    gens['nonzero:quintic_term'] = [f.coeff(t, 5)]
    gens['nonzero:quartic_line'] = [p['q%d' % i] for i in range(1, 6)]
    gens['output:physical_quintic'] = [sp.expand(c**(5 - i) * f.coeff(t, i)) for i in range(1, 6)]
    return gens


def my_joint(p):
    f = poly([p['f%d' % i] for i in range(1, 6)]); g = poly([p['g%d' % i] for i in range(1, 6)])

    def todict(u):
        P = sp.Poly(sp.expand(u), t)
        return {m[0]: cc for m, cc in zip(P.monoms(), P.coeffs())}
    mom = []
    for d in (1, 2, 3):
        for aa in range(0, 4 - d):
            u = f
            for _ in range(d):
                u = J(u, t)
            mom.append(pair(todict(t**aa * u), todict(g)))
    m = [pair(todict(t**j * f), todict(g)) for j in range(4)]
    Delta = m[0] * m[2] - m[1]**2; sigma = m[0] * m[3] - m[1] * m[2]; pi_ = m[1] * m[3] - m[2]**2
    D = lambda s: Delta * s**2 - sigma * s + pi_
    Kp = sum(KCOEF[j] * t**(j + 1) for j in range(7))

    def Kminors(u, nodepoly):
        cols = [sp.expand(nodepoly * u), J(u, t), t * J(u, t), J(J(u, t), t), Kp]
        A = sp.Matrix([tolist(x_, t, 1, 7) for x_ in cols]).T
        return minors(A, 5)
    return {'zero:central_edge': mom, 'zero:left_K': Kminors(f, D(t)), 'zero:right_K': Kminors(g, D(1 - t)),
            'nonzero:hankel': [Delta], 'nonzero:no_zero': [pi_], 'nonzero:no_one': [Delta - sigma + pi_],
            'nonzero:distinct': [sigma**2 - 4 * Delta * pi_]}


def compare(mine_fn, circ, groups, names, npts=3):
    pts = [{n: Fraction(random.randint(-30, 30), random.randint(1, 9)) for n in names} for _ in range(npts)]
    vals = [circ.eval(p) for p in pts]
    mys = [mine_fn({n: sp.Rational(p[n].numerator, p[n].denominator) for n in names}) for p in pts]
    ok = True
    for key, idxs in groups.items():
        nm = len(mys[0][key])
        myvals = [[sp.Rational(mys[s][key][i]) for s in range(npts)] for i in range(nm)]
        used = set()
        for ji in idxs:
            jv = [sp.Rational(v[ji].numerator, v[ji].denominator) for v in vals]
            match = None
            for mi, mv in enumerate(myvals):
                if not all((x == 0) == (y == 0) for x, y in zip(mv, jv)):
                    continue
                if all(x == 0 for x in mv):
                    match = (mi, 'zero at all test points'); break
                rs = {y / x for x, y in zip(mv, jv) if x != 0}
                if len(rs) == 1:
                    match = (mi, rs.pop()); break
            if match is None:
                ok = False
            else:
                used.add(match[0])
            print('   %-17s json node %4d -> mine #%s' % (key, ji, match))
        if len(used) != nm:
            print('   %-17s NOT ALL OF MY GENERATORS MATCHED: %s of %d' % (key, sorted(used), nm))
            ok = False
    return ok


def main():
    b2 = json.load(open(ROOT + '/branch2.json'))
    names = ['h%d' % i for i in range(1, 6)] + ['q%d' % i for i in range(1, 6)] + ['lambda', 'c']
    allok = True
    for flag in ('F2', 'F4'):
        js = b2['single'][flag]
        circ = Circuit(js['nodes'])
        groups = {'zero:' + k: v for k, v in js['zero'].items()}
        groups.update({'nonzero:' + k: v for k, v in js['nonzero_groups'].items()})
        groups.update({'output:' + k: v for k, v in js['outputs'].items()})
        print(flag)
        allok &= compare(lambda p: my_single(flag, p), circ, groups, names)
    jn = b2['joint']
    circ = Circuit(jn['nodes'])
    names = ['f%d' % i for i in range(1, 6)] + ['g%d' % i for i in range(1, 6)]
    groups = {'zero:' + k: v for k, v in jn['zero'].items()}
    groups.update({'nonzero:' + k: v for k, v in jn['nonzero_groups'].items()})
    print('joint')
    allok &= compare(my_joint, circ, groups, names)
    print('ALL GENERATORS MATCH' if allok else 'MISMATCH')


if __name__ == '__main__':
    main()
