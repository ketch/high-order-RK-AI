# Checker B: which normalization of the processor is free?  If d * alpha = e * d (d first, then alpha), test
# d' = e_theta * d (e_theta first) and d'' = d * e_theta, e_theta(t) = theta^|t| / gamma(t).  [N, 120 digits]
import json
from fractions import Fraction as Fr
from mpmath import mp, mpf
from trees_b import compose, rk_character, gamma, order
from eff_b import System, h_extend, tree_list
mp.dps = 120
box = json.load(open('data/box_m66_2.json'))['form_d_author_fixed']
S = System(6, 6, False, 'd')
v = dict(zip(box['names'], [mpf(x) for x in box['x0']]))
for k, q in box['fixed'].items():
    q = Fr(q)
    v[k] = mpf(q.numerator) / q.denominator
A, b, fv = S.unpack([v[n] for n in S.names], mpf(0))
trees = [t for n in range(1, 7) for t in tree_list(n, False)]
al = rk_character(A, b, trees, mpf(0), mpf(1))
d = h_extend(fv, 6, False, mpf(0))
e = {t: mpf(1) / gamma(t) for t in trees}
th = mpf('0.3')
et = {t: th ** order(t) / gamma(t) for t in trees}
d1 = {t: compose(et, d, t) for t in trees}      # e_theta first, then d
d2 = {t: compose(d, et, t) for t in trees}      # d first, then e_theta
for name, g in (('d', d), ('e_theta * d', d1), ('d * e_theta', d2)):
    r = max(abs(compose(g, al, t) - compose(e, g, t)) for t in trees if order(t) <= 6)
    print('%-12s: g(.) = %s, max |(g*alpha - e*g)(t)| over |t| <= 6: %s' % (name, mp.nstr(g[()], 3), mp.nstr(r, 3)))
