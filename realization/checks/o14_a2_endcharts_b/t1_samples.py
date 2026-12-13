"""Task 1 / controls [M]: the 20 branch-3 one-end deletion witnesses of cgpt/.../interior/sample_points.json
(entries [p, a, b, lambda, c, w, omitted-equation-holds]; README: delete only E_3 + W E_4 = 0) evaluated in MY
A2 one-end system. Each must satisfy: chart condition, flag, tail, Phi = 0, the node quadratic, rank six, all
nonzero conditions; the linear node equation must hold exactly when recorded. Also prints the division value
u(1-w) (not part of ChatGPT's exported system).
"""
import json, sys
import sympy as sp
from a2lib import *

ROOT = sys.argv[1] if len(sys.argv) > 1 else '../../../cgpt/order14-24/interior'
SCALE = {0: 2}   # json q = SCALE * my q in chart 0 (t1_compare.log); lambda_mine = SCALE * lambda_json


def md(x, p):
    x = sp.Rational(x)
    return int(x.p) % p * pow(int(x.q) % p, -1, p) % p


def run():
    pts = json.load(open(ROOT + '/sample_points.json'))
    op = json.load(open(ROOT + '/openings.json'))
    allok = True
    for key, (p, av, bv, lv, cv, wv, full) in sorted(pts.items()):
        br, ch, flag = key.split('/')
        if br != '3':
            continue
        ch = int(ch)
        rows, hl, ql, g = chart(ch)
        sub = {a: av, b: bv}
        lam = lv * SCALE.get(ch, 1)
        hv = [md(sp.sympify(x).subs(sub), p) for x in hl]
        qv = [md(sp.sympify(x).subs(sub), p) for x in ql]
        res = {}
        if ch in EXC:
            res['chart'] = md(EXC[ch]['cond'].subs(sub), p) == 0
        gens = one_end(flag, hv, qv, lam, cv, wv)
        red = lambda L: [md(x, p) for x in L]
        res['flag'] = not any(red(gens['zero:opening']))
        res['tail'] = not any(red(gens['zero:second_integral']))
        res['Phi'] = not any(red(gens['zero:scale']))
        res['rank6'] = any(red(gens['nonzero:rank_six']))
        res['indep4'] = any(red(gens['nonzero:independent_four']))
        nz = all(any(red(gens['nonzero:' + k])) for k in ('scale', 'linear_term', 'quintic_term', 'quartic_line',
                                                           'nonzero_node', 'node_differs_from_one'))
        res['nonzero'] = nz and all(md(sp.sympify(s.replace('^', '**'), locals={'a': a, 'b': b}).subs(sub), p) != 0
                                    for s in op[ch]['nonzero']) and md(g.subs(sub), p) != 0
        # node equations from a Cramer pivot that is nonzero mod p
        f = poly([(hv[i] + lam * qv[i]) % p for i in range(5)])
        W = None
        for drop in range(6, -1, -1):
            piv, E = node_E(f, cv, drop)
            if md(piv, p):
                E = red(E); W = wv * pow(cv, -1, p) % p
                break
        quad = (E[0] + E[1] * W + E[2] * W * W) % p
        lin = (E[3] + E[4] * W) % p
        res['quadratic'] = quad == 0
        node_all = not any(red(gens['zero:node_identity']))
        ok = all(res.values()) and ((lin == 0) == bool(full)) and (node_all == bool(full))
        allok &= ok
        print('%-8s p=%2d %s linear=0:%-5s (recorded %-5s) 21 minors=0:%-5s division u(1-w)=%d  %s' % (
            key, p, ' '.join('%s=%s' % kv for kv in res.items()), lin == 0, full, node_all,
            md(gens['division'][0], p), 'OK' if ok else 'MISMATCH'))
    print('ALL 20 WITNESSES CONSISTENT' if allok else 'MISMATCH')


if __name__ == '__main__':
    run()
