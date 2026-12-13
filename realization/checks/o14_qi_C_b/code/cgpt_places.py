"""Check C-b: the places at p = 1009 stated in round3.md and bb/README ("I-alpha"), tested with this check's
own code (code/opp.py); a cross-check only, the proof in NOTES.md uses the places of code/places.py."""
import sys
import flint
from opp import Field, load_source, scale_poly, poly_in_T, deriv_dict, trace_test

W = sys.argv[1]
Pd, Qd, Cd, par = load_source(W)
p = 1009
F = Field(p)
facs = {'D': [], 'T': []}
for line in open(f'{W}/data/crit_factors.txt'):
    X, e, *co = line.split()
    facs[X].append((int(e), flint.fmpz_poly([int(v) for v in co])))


def lin_root(h):
    co = h.coeffs()
    return (-int(co[0])) * pow(int(co[1]), -1, p) % p


def find(X, deg, e):
    return [h for ee, h in facs[X] if h.degree() == deg and ee == e][0]


cases = [('D', 196, 1, 526, 236), ('D', 196, 2, 845, 986), ('T', 196, 2, 845, 986), ('T', 162, 1, 285, 107)]
for X, deg, e, D0, T0 in cases:
    h = find(X, deg, e)
    hp = flint.nmod_poly([int(v) % p for v in h.coeffs()], p)
    simple = int(hp(D0)) == 0 and int(hp.derivative()(D0)) != 0
    Cb = poly_in_T(Cd, D0, p)
    G = Cb.gcd(poly_in_T(deriv_dict(Cd, X), D0, p))
    node = lin_root(G) if G.degree() == 1 else None
    Sg = scale_poly(Pd, D0, T0 % p, p).gcd(scale_poly(Qd, D0, T0 % p, p))
    res = []
    for g, m in Sg.factor()[1]:
        if g.degree() == 1:
            c0 = lin_root(g)
            r = trace_test(F, par, D0, T0 % p, c0)
            res.append((c0, r.get('tau'), r.get('membership_residue_zero'), r.get('E_zero')))
    print(f'C_{X} factor deg {deg} mult {e} at (1009, {D0}, {T0}): simple root {simple}, deg C(D0,.) = {Cb.degree()}, '
          f'residue node {node} (stated {T0}), scale gcd degree {Sg.degree()}, (c0, tau, membership, E=0): {res}')
h = find('T', 36, 1)
D0 = 474
hp = flint.nmod_poly([int(v) % p for v in h.coeffs()], p)
Cb = poly_in_T(Cd, D0, p)
print(f'lc factor at (1009, 474): simple root {int(hp(D0)) == 0 and int(hp.derivative()(D0)) != 0}, '
      f'deg C(D0,.) = {Cb.degree()}, deg gcd(C, C_T) = {Cb.gcd(poly_in_T(deriv_dict(Cd, "T"), D0, p)).degree()}')
# curve control of bb/README: (p, D, T) = (1009, 2, 802), unique common scale 320
Sg = scale_poly(Pd, 2, 802, p).gcd(scale_poly(Qd, 2, 802, p))
c0 = lin_root(Sg) if Sg.degree() == 1 else None
r = trace_test(F, par, 2, 802, c0) if c0 is not None else {}
print(f'curve control (1009, 2, 802): C = {int(poly_in_T(Cd, 2, p)(802))}, scale gcd degree {Sg.degree()}, '
      f'c0 = {c0} (stated 320), tau = {r.get("tau")}, membership {r.get("membership_residue_zero")}')
