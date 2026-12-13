"""[M] Compare my criterion for the common-quartic component (q* = t(t-1)(t-k)(t-x) in V = <h, q> of chart 3) with
ChatGPT's common-quartic curve in remaining.json (data only), modulo p, for several k."""
import json, sys, os
import sympy as sp
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'o14_a2_endcharts_b'))
import a2lib
p = int(sys.argv[1])
a, b, t = a2lib.a, a2lib.b, a2lib.t
curve = sp.sympify(json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
    '../../../cgpt/order14-24/interior/end_checks/remaining.json')))['common_quartic']['curve'].replace('^', '**'),
    locals={'a': a, 'b': b})
rows, hl, ql, g = a2lib.chart(3)
Fm = sp.GF(p)
Fp = lambda v: int(sp.Rational(v).p * pow(int(sp.Rational(v).q), -1, p)) % p
for k0 in range(2, 12):
    hk = [sp.Poly(sp.expand(z.subs(a, k0)), b) for z in hl]
    qk = [sp.Poly(sp.expand(sp.cancel(z).subs(a, k0)), b) for z in ql]
    mine = []
    for x0 in range(p):
        h = [Fp(z.eval(x0)) for z in hk]; q = [Fp(z.eval(x0)) for z in qk]
        qs = sp.Poly(sp.expand(t * (t - 1) * (t - k0) * (t - x0)), t)
        qs = [int(qs.coeff_monomial(t ** i)) % p for i in range(1, 5)] + [0]
        M = DomainMatrix.from_list_sympy(3, 5, [h, q, qs]).convert_to(Fm)
        M2 = DomainMatrix.from_list_sympy(2, 5, [h, q]).convert_to(Fm)
        if M2.rank() == 2 and M.rank() == 2:
            mine.append(x0)
    C = sp.Poly(curve.subs(a, k0), b)
    theirs = [x0 for x0 in range(p) if C.eval(x0) % p == 0]
    print('k = %2d: my criterion x = %s; roots of the remaining.json curve: %s' % (k0, mine, theirs))
