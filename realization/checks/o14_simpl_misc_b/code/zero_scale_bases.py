"""Claim 1, disjointness: the round-7 scale-zero groups (467) lie over bases different from the bases k = 1,
k = infinity and q = 6k^2-15k+10 = 0 of the round-8/10 zero-scale Newton groups (224).
Reads round-7 boundary.json (data only). For the two modular groups (degrees 110, 80; base polynomial h in k over
F_p, p = 1000003, ascending coefficients) we test h(1) != 0 and gcd(h, q) = 1 mod p. A characteristic-0 point lifting
a residue k0 has k = k0 mod p, so k0 != 1 and q(k0) != 0 mod p exclude k = 1 and q(k) = 0; k is finite (Hensel lift
of a finite residue). The exact groups (sextic, two cubics, (2k-1)(3k^2-3k-1)) are tested over Q.
usage: python3 zero_scale_bases.py BOUNDARY_JSON"""
import json, sys
import sympy as sp

p = 1000003
d = json.load(open(sys.argv[1]))
k = sp.symbols('k')
q = 6*k**2 - 15*k + 10

def polymod(coeffs):
    return sp.Poly(list(reversed([int(c) % p for c in coeffs])), k, modulus=p)

for i, g in enumerate(d['zero'][:2]):
    h = polymod(g['h'])
    qp = sp.Poly(q, k, modulus=p)
    print(f'group {i+1}: degree {h.degree()}, h(1) mod p = {h.eval(1) % p}, deg gcd(h, q) mod p = '
          f'{sp.gcd(h, qp).degree()}, deg gcd(h, k) = {sp.gcd(h, sp.Poly(k, k, modulus=p)).degree()}')
    assert h.eval(1) % p != 0 and sp.gcd(h, qp).degree() == 0

for name, f in [('sextic 360k^6-...', 360*k**6-918*k**5+585*k**4+66*k**3-9*k**2-6*k+1),
                ('cubic 10k^3-7k^2+7k-1', 10*k**3-7*k**2+7*k-1),
                ('cubic 6k^3-9k^2-3k+1', 6*k**3-9*k**2-3*k+1),
                ('(2k-1)(3k^2-3k-1)', (2*k-1)*(3*k**2-3*k-1))]:
    g1 = sp.gcd(sp.Poly(f, k), sp.Poly(q, k))
    print(f'{name}: f(1) = {f.subs(k, 1)}, gcd with q over Q: {g1.as_expr()}')
    assert f.subs(k, 1) != 0 and g1.degree() == 0
print('all round-7 scale-zero bases avoid k = 1, k = infinity and q = 0')
