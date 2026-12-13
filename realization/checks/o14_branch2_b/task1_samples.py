"""Task 1, part 3 [M]: the 20 branch-2 one-end deletion witnesses in interior/sample_points.json
(entries [p, a, b, lambda, c, w, omitted-equation-holds]) evaluated in MY one-end system
(task1_openings.chart_data + the README generators). Each must satisfy every generator except
Phi' (= 0 exactly when the recorded flag is true), with all nonzero groups and the chart's
nonzero conditions satisfied. This is a positive control of my construction against an
independent set of points, not a proof of anything.
"""
import json, sys
from itertools import combinations
import sympy as sp
from common import *
from task1_openings import chart_data, cofactor, proportional, a, b, t

ROOT = sys.argv[1] if len(sys.argv) > 1 else '../../../cgpt/order14-24/interior'
op = json.load(open(ROOT + '/openings.json'))
sp_ = json.load(open(ROOT + '/sample_points.json'))
exc = {4: dict(k=a, x=2, uv='affine'), 5: dict(k=a, x=2, uv='reciprocal'), 6: dict(k=a, x=5 - 3 * a, uv='affine'),
       7: dict(k=a, x=5 - 3 * a, uv='reciprocal'), 8: dict(k=a, x=0, uv='affine'), 9: dict(k=a, x=0, uv='reciprocal')}
conds = {4: 2 * a - 3, 5: 2 * a - 3, 6: 9 * a**2 - 23 * a + 15, 7: 9 * a**2 - 23 * a + 15, 8: 6 * a - 5, 9: 6 * a - 5}


def modp(expr, p):
    expr = sp.Rational(sp.sympify(expr))  # (sp.nsimplify mangles some rationals, e.g. 1552/45)
    n, d = sp.fraction(sp.together(expr))
    n = int(n) % p; d = int(d) % p
    assert d != 0, 'denominator vanishes mod p'
    return n * pow(d, -1, p) % p


def run():
    allok = True
    for key, (p, av, bv, lv, cv, wv, omitted_ok) in sp_.items():
        br, ch, flag = key.split('/')
        if br != '2':
            continue
        ch = int(ch)
        rows, h = chart_data(op[ch]['state'], exc.get(ch))
        q, g, raw = cofactor(rows)
        if ch not in conds:
            # the pencil coordinate lambda refers to the archived scale of q; my q differs by a constant
            qj = [sp.sympify(s_.replace('^', '**'), locals={'a': a, 'b': b}) for s_ in op[ch]['q']]
            r = proportional(qj, q)
            q = [sp.expand(r * x) for x in q]
        sub = {a: av, b: bv}
        if ch in conds:
            assert modp(conds[ch].subs(sub), p) == 0, 'chart condition'
        # rational functions of (a,b) -> mod p values
        hv = [modp(sp.sympify(x).subs(sub), p) for x in tolist(h, t, 1, 5)]
        qv = [modp(sp.sympify(x).subs(sub), p) for x in q]
        fv = [(hv[i] + lv * qv[i]) % p for i in range(5)]
        T = sp.symbols('T')
        P = lambda cs: sum(sp.Integer(ci) * T**(i + 1) for i, ci in enumerate(cs))
        hpol, qpol, fpol = P(hv), P(qv), P(fv)
        red = lambda M: sp.Matrix(M).applyfunc(lambda z: modp(z, p))
        res = {}
        if flag == 'F2':
            A = sp.Matrix([tolist(x, T, 1, 6) for x in [hpol, qpol, T * hpol, T * qpol, J(fpol, T)]]).T
            res['flag'] = all(modp(A[list(rs), :].det(), p) == 0 for rs in combinations(range(6), 5))
        else:
            A = sp.Matrix([tolist(x, T, 1, 5) for x in [hpol, qpol, T * sp.diff(fpol, T)]]).T
            res['flag'] = all(modp(A[list(rs), :].det(), p) == 0 for rs in combinations(range(5), 3))
        Qc = Q2cols(fpol, T)
        A7 = sp.Matrix([tolist(x, T, 1, 7) for x in Qc + [J(J(qpol, T), T)]]).T
        res['tail'] = modp(A7.det(), p) == 0
        M = [modp(m, p) for m in signed_normal(Qc, T)]
        res['rank6'] = any(M)
        Phi = sum(KCOEF[j] * M[j] * cv**j for j in range(7)) % p
        dPhi = sum(j * KCOEF[j] * M[j] * cv**(j - 1) for j in range(1, 7)) % p
        res['Phi'] = Phi == 0
        res['nonzero'] = cv % p != 0 and fv[0] != 0 and fv[4] != 0 and any(qv)
        nzc = all(modp(sp.sympify(s.replace('^', '**'), locals={'a': a, 'b': b}).subs(sub), p) != 0 for s in op[ch]['nonzero'])
        res['chart_nonzero'] = nzc
        ok = all(res.values()) and ((dPhi == 0) == omitted_ok)
        allok &= ok
        print('%-8s p=%2d  %s  Phi\'=0: %-5s (recorded %s)  %s' % (key, p, ' '.join('%s=%s' % kv for kv in res.items()),
                                                               dPhi == 0, omitted_ok, 'OK' if ok else 'MISMATCH'))
    print('ALL 20 WITNESSES CONSISTENT' if allok else 'MISMATCH')


if __name__ == '__main__':
    run()
