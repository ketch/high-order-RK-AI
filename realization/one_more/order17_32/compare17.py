"""The dehomogenized generators of prove17.py and the equations of direct17.py span the same space over Q, for all 12 cases.
(direct17.py was written first, from the differential equations and the moments; prove17.py uses formulas for the coefficients.)"""
from sympy import Matrix
from direct17 import system
from prove17 import raw

def span(ps, mons): return Matrix([[p.get(m, 0) for m in mons] for p in ps])

for n in ('Y1', 'Y0', 'Y2'):
    for D in range(4, 8):
        R, eqs, x = system(n.replace('Y0', 'Y1'), D); g = {str(a): b for a, b in zip(R.symbols, R.gens)}; names, grp, gens = raw(n, D)
        if n == 'Y0': eqs = [p.compose(g['z'], R(0)) for p in eqs]; g['z'] = R(0)
        e1, e2 = g['e1'], g['e2']
        val = dict(n2=R(1), w1=R(1), w2=R(1), w3=R(1), f=g['f'], s=g['s'], g=g['g'], S=2-e1, G=1-e1+e2, H=g['h']-12, c=g['z'], b=g['f']*g['z'])
        val.update({'r%d' % k: g['w%d' % k] for k in range(3, 8)}); v = [val[a] for a in names]; ps = []
        for p in gens:
            q = R(0)
            for m, c in p.terms():
                t = R(c)
                for a, e in zip(v, m): t = t*a**e if e else t
                q += t
            if q != 0: ps.append(q)
        mons = sorted({m for p in ps+eqs for m in p.keys()})
        a, b, c = span(ps, mons).rank(), span(eqs, mons).rank(), span(ps+eqs, mons).rank()
        print(n, 'D =', D, ': ranks', a, b, 'together', c, 'equal' if a == b == c else 'DIFFERENT'); assert a == b == c
