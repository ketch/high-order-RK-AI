"""Discovery (msolve, modulo p) and verification (own code, whole residue algebra) of blow-up places.

Usage: python3 blowup_run.py BASE CASE [--perturb]      BASE in {pure, j}, CASE in {A, B, C}

msolve is used only to find a parametrization of the solutions modulo p = 1000003 by a random linear form
LF.  The verifier then checks in A = F_p[LF]/(m), with own code: m squarefree, all equations of the leading
system vanish, its Jacobian is a unit (for j the cubic of kj is added as an equation), the guards are units.
Hensel's lemma then gives deg m distinct characteristic-zero solutions, each the centre of one smooth germ
of the six rows (implicit function theorem), i.e. one place of the source curve (quoted coverage).
"""
import ast
import json
import os
import random
import subprocess
import sys
import sympy as sp
from common import *  # noqa

WORK = os.path.join(HERE, '..', 'work')


def guard_polys(base, case):
    X = sp.Symbol('X')
    yS, zS, aS, wS = sp.symbols('y z a w')
    g = []
    if base == 'pure':
        g += [X, X - 1, 6 * X**2 - 15 * X + 10, 4 * X - 5, X - 2, 3 * X**2 - 7 * X + 5, 4 * X**2 - 9 * X + 5,
              4 * X**3 - 15 * X**2 + 20 * X - 10]
    g += [yS]
    if case == 'A':
        g += [zS, 1 + zS]
    elif case == 'B':
        g += [aS]
    else:
        g += [wS, 1 + wS]
    return g


def system(base, case):
    import blowup2 as b2
    eqs_, unk, info = b2.build(base, case)
    out = []
    for dg, f in eqs_:
        f2, cont = b2.strip(f, base)
        out.append(sp.expand(f2.as_expr()))
    unk = [sp.Symbol(u) for u in unk]
    if base == 'j':
        unk = unk + [sp.Symbol('kj')]
        out.append(sp.expand(b2.JCUBIC.as_expr()))
    return out, unk, info


def to_ms(polys, gens, p):
    lines = []
    for ex in polys:
        Pe = sp.Poly(sp.expand(ex), *gens)
        terms = []
        for mon, cf in zip(Pe.monoms(), Pe.coeffs()):
            cf = sp.Rational(cf)
            c_ = (int(cf.p) % p) * pow(int(cf.q) % p, p - 2, p) % p
            if c_ == 0:
                continue
            m = '*'.join(('%s^%d' % (v, d) if d > 1 else str(v)) for v, d in zip(gens, mon) if d)
            terms.append(str(c_) + ('*' + m if m else ''))
        s_ = '+'.join(terms) if terms else '0'
        assert '(' not in s_ and ')' not in s_
        lines.append(s_)
    return lines


def run(base, case, perturb=False, seed=1):
    polys, unk, info = system(base, case)
    random.seed(seed)
    LF = sp.Symbol('LF')
    S0 = sp.Symbol('S0')
    coeffs = [random.randrange(1, 50) for _ in unk]
    lin = LF - sum(c_ * u for c_, u in zip(coeffs, unk))
    g = sp.Integer(1)
    for gg in guard_polys(base, case):
        g = g * gg
    if base == 'pure' and case == 'A':
        # X separates the solutions (checked: the parametrization below is in the last variable);
        # this is much cheaper for msolve than a random linear form
        LF = sp.Symbol('X')
        lin_first = [u for u in unk if str(u) in ('W', 'F', 'B', 'H', 'Z', 'l', 'lam')]
        rest = sorted([u for u in unk if str(u) not in ('W', 'F', 'B', 'H', 'Z', 'l', 'lam', 'X')], key=lambda u: str(u) != 'y')
        gens = tuple(lin_first + [S0] + rest + [LF])
        allp = polys + [sp.expand(S0 * g - 1)]
        unk = lin_first + rest + [LF]
    else:
        gens = tuple([S0] + unk + [LF])
        allp = polys + [sp.expand(S0 * g - 1), lin]
    tag = '%s_%s' % (base, case)
    os.makedirs(WORK, exist_ok=True)
    fin = os.path.join(WORK, 'bu_%s.ms' % tag)
    fout = os.path.join(WORK, 'bu_%s.out' % tag)
    with open(fin, 'w') as f:
        f.write(','.join(str(v) for v in gens) + '\n%d\n' % P + ',\n'.join(to_ms(allp, gens, P)) + '\n')
    subprocess.run(['msolve', '-f', fin, '-o', fout, '-P', '1', '-t', '1'], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    d = ast.literal_eval(open(fout).read().strip().rstrip(':'))
    if d[1] == [-1] or d[0] != 0:
        return dict(tag=tag, msolve=str(d)[:200])
    pchar, nv, deg, names, linf = d[1][0], d[1][1], d[1][2], d[1][3], d[1][4]
    assert linf == [0] * (nv - 1) + [1], linf
    blk = d[1][5][1]
    elim = blk[0][1]
    assert blk[1] == [0, [1]]
    assert is_squarefree(elim, P), 'eliminant not squarefree'
    A = Algebra(elim, P)
    byname = {nm: A.elt(ent[0][1]) for nm, ent in zip(names[:-1], blk[2])}
    byname[names[-1]] = A.gen()
    if base == 'pure' and case == 'A':
        vals = [None] + [byname[str(u)] for u in unk] + [None]   # pt = vals[1:-1], ends with X
    else:
        vals = [byname['S0']] + [byname[str(u)] for u in unk] + [A.gen()]
    # sign convention: try both
    tl = [[[list(m), int(c_) % P if sp.Rational(c_).q == 1 else
            (int(sp.Rational(c_).p) % P) * pow(int(sp.Rational(c_).q) % P, P - 2, P) % P]
           for m, c_ in zip(sp.Poly(ex, *unk).monoms(), sp.Poly(ex, *unk).coeffs())] for ex in polys]

    def Fun(v):
        one = v[0] * 0 + 1
        return [eqs.evalpoly(tt, v, one) for tt in tl]
    pt = vals[1:-1]
    ok = not any(x for x in Fun(pt))
    if not ok:
        pt = [-x for x in pt[:-1]] + [pt[-1]] if (base == 'pure' and case == 'A') else [-x for x in pt]
        ok = not any(x for x in Fun(pt))
    if perturb:
        pt[0] = pt[0] + 1
        ok = not any(x for x in Fun(pt))
    if not ok:
        return dict(tag=tag, result='REJECTED: equations do not vanish', places=A.n)
    J, _ = jacobian(Fun, pt, A)
    det = det_berkowitz(J, A.elt(1), A.elt(0))
    unit(det, 'Jacobian')
    sub = {u: v for u, v in zip(unk, pt)}
    one = A.elt(1)
    for gg in guard_polys(base, case):
        gl = [[list(m), int(c_)] for m, c_ in zip(sp.Poly(gg, *unk).monoms(), sp.Poly(gg, *unk).coeffs())]
        unit(eqs.evalpoly(gl, pt, one), str(gg))
    res = dict(tag=tag, places=A.n, jacobian_unit=True, unknowns=[str(u) for u in unk])
    res['point'] = {str(u): v for u, v in zip(unk, pt)}
    res['algebra'] = A
    return res


if __name__ == '__main__':
    base, case = sys.argv[1], sys.argv[2]
    r = run(base, case, '--perturb' in sys.argv)
    r.pop('point', None)
    r.pop('algebra', None)
    print(r)
