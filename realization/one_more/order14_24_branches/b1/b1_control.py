"""b1_control.py : positive control on the encodings (README Sec. 6 tests vs. README Sec. 8 system).
At a degree-one place of the single (b,k) orbit where the left opening nodes (c,Y,X) of the
branch-1 system are also rational, evaluate the left-end II-beta F2 generators of prefix.make
(physical nodes cK, YK, XK) and list which vanish.  Expected: every generator except the partner
row B(J^2 h, J g) vanishes (the system of README Sec. 8 was derived from the left II-beta F2
conditions without the partner).  Also evaluates the five system polynomials."""
import os, sys, itertools as it
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cgpt_copy'))
os.environ.setdefault('QUOTIENT_LIB', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'quotient.so'))
import flint
import sympy as S
from endpoint_pair import shape
from endpoint_opening import middle_row
from prefix import make, residues
from double_controls import null
from drop import red
X, Y, c, b, kc = S.symbols('X Y c b kc')
L = dict(l.split(' ', 1) for l in open('b1_polys.txt').read().splitlines())
P = {n: S.Poly(S.sympify(L[n].replace('^', '**')), X, Y, c, b) for n in ('W', 'Ds', 'Es', 'Xr', 'V')}
P1 = S.Poly(S.sympify(L['P1'].replace('^', '**')), b, kc)
gco = list(map(int, open(sys.argv[1]).read().split()))


def ev(Pl, vals, p):
    return sum(int(a)*1*__import__('math').prod(pow(v, e, p) for v, e in zip(vals, m)) for m, a in Pl.terms()) % p


def uroots(coeffs, p):
    a = flint.nmod_poly([x % p for x in coeffs], p)
    if a.degree() <= 0:
        return []
    return [int((-int(h[0])*pow(int(h[1]), -1, p)) % p) for h, e in a.factor()[1] if h.degree() == 1]


def coeffs_in(Pl, var_index, fixed, p):
    # univariate coefficients (ascending) in variable var_index with others fixed (dict index->value)
    d = {}
    for m, a in Pl.terms():
        t = int(a)
        for i, e in enumerate(m):
            if i != var_index and e:
                t = t*pow(fixed[i], e, p)
        d[m[var_index]] = (d.get(m[var_index], 0) + t) % p
    n = max(d)
    return [d.get(i, 0) for i in range(n + 1)]


found = 0
for p in S.primerange(1009, 6000):
    if gco[-1] % p == 0:
        continue
    for B in uroots(gco, p):
        for C in uroots(coeffs_in(P['W'], 2, {3: B}, p), p):
            if C == 0:
                continue
            for Yv in uroots(coeffs_in(P['Ds'], 1, {2: C, 3: B}, p), p):
                if ev(P['Es'], (0, Yv, C, B), p):
                    continue
                for Xv in uroots(coeffs_in(P['Xr'], 0, {1: Yv, 2: C, 3: B}, p), p):
                    if ev(P['V'], (Xv, Yv, C, B), p):
                        continue
                    for K in uroots(coeffs_in(P1, 1, {0: B}, p), p):
                        if K in (0, 1):
                            continue
                        f = [red(z, p)*pow(K, 5 - j, p) % p for j, z in enumerate(shape(1, 5, B))]
                        M = [[red(z, p) for z in middle_row(f, j, l)] for l in range(1, 4) for j in range(4 - l)]
                        g0 = null(M, p)
                        if g0 is None:
                            continue
                        g0 = [0] + g0
                        gs, n = make(f, g0, K, 'II', 'b', 'F2', p, zero_edge=True)
                        vals = residues(gs, (C*K % p, Yv*K % p, Xv*K % p), p)
                        print('p', p, 'b', B, 'c', C, 'Y', Yv, 'X', Xv, 'k', K,
                              'system values', [ev(P[n_], (Xv, Yv, C, B), p) for n_ in ('W', 'Ds', 'Es', 'Xr', 'V')],
                              '| left IIb F2 generators at physical (cK,YK,XK):', vals, flush=True)
                        found += 1
                        if found >= 3:
                            sys.exit(0)
