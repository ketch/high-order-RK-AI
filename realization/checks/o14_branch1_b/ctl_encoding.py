"""Check B, encoding control [M]: at F_p-points of the branch-1 system I (my polynomials), with b = 5 or 6
(rational roots of e), the endpoint end's II-beta F2 generators of orbits_b.make_tests that encode the
F2 inclusion (the three 2x2 minors of [pi h, pi(th)]) and the stage-seven equation must vanish, since
D, E were derived from exactly these conditions (README Sec. 8).  The pairing row and the rank-two
minors are extra conditions not contained in I and are only reported.

Usage: python ctl_encoding.py my_polys.txt [b1_e.txt]   (with b1_e.txt: b runs over the roots of e mod p)
"""
import sys
import flint
import sympy as S
from orbits_b import make_tests, Fcoef_mod

X, Y, c, b = S.symbols('X Y c b')
P = {}
for line in open(sys.argv[1]):
    n, s = line.split(' ', 1)
    P[n] = S.Poly(S.sympify(s.replace('^', '**')), X, Y, c, b)


def roots(poly_coeffs_desc, p):
    f = flint.nmod_poly([int(x) % p for x in reversed(poly_coeffs_desc)], p)
    if f.degree() <= 0:
        return []
    return sorted({int((-int(h[0]) * pow(int(h[1]), -1, p)) % p) for h, e in f.factor()[1] if h.degree() == 1})


def ev(Pl, vals, p):
    s = 0
    for mon, co in Pl.terms():
        t = int(co) % p
        for v, e in zip(vals, mon):
            t = t * pow(v, e, p) % p
        s = (s + t) % p
    return s


eco = [int(x) for x in open(sys.argv[2]).read().split()] if len(sys.argv) > 2 else None
found = 0
generic = 0
for p in S.primerange(10007, 14000):
    Bs = [5, 6] if eco is None else roots(list(reversed(eco)), p)
    for B in Bs:
        Wc = S.Poly(P['W'].as_expr().subs(b, B), c)
        for C in roots([int(x) for x in Wc.all_coeffs()], p):
            if C == 0:
                continue
            Dy = S.Poly(P['Ds'].as_expr().subs({b: B, c: C}), Y)
            Ey = S.Poly(P['Es'].as_expr().subs({b: B, c: C}), Y)
            Ys = set(roots([int(x) for x in Dy.all_coeffs()], p)) & set(roots([int(x) for x in Ey.all_coeffs()], p))
            for Yv in sorted(Ys):
                if Yv in (0, C):
                    continue
                Xx = S.Poly(P['Xr'].as_expr().subs({b: B, c: C, Y: Yv}), X)
                for Xv in roots([int(x) for x in Xx.all_coeffs()], p):
                    if ev(P['V'], (Xv, Yv, C, B), p):
                        continue
                    lc = int(Dy.LC()) % p
                    if lc == 0:
                        continue
                    pt = (Xv, Yv, C, B)
                    assert all(ev(P[n], pt, p) == 0 for n in ('W', 'Ds', 'Es', 'Xr', 'V'))
                    Fm = Fcoef_mod(B, p)              # unit scale (central node 1), same units as c, Y, X
                    gens, names, ctx = make_tests(Fm, [0] * 6, p, 'II', 'beta', 'F2')
                    f2 = [int(g(C, Yv, Xv)) for g, d in gens if d == (4, 2, 2)]
                    s7 = [int(g(C, Yv, Xv)) for g, d in gens if d == (5, 3, 0)]
                    rk = [int(g(C, Yv, Xv)) for g, d in gens if d in ((6, 3, 3), (6, 3, 2))]
                    print('p', p, 'b', B, 'point (c,Y,X)', (C, Yv, Xv), 'm != 0;',
                          'F2 minors', f2, 'stage-seven', s7,
                          '| not in I: rank-two minors', rk, flush=True)
                    assert len(f2) >= 1 and len(s7) == 1 and all(x == 0 for x in f2 + s7)
                    found += 1
                    generic += (Yv != 1 or Xv != 1)
    if generic >= 6:
        break
print('[M] encoding control: F2 minors and stage-seven equation vanish at', found, 'F_p-points of I with m != 0,',
      generic, 'of them with (Y,X) != (1,1)')
assert found > 0
