"""Group D: transverse crossings of the source curve with the pure surface Delta = 0.  Own derivation.

On Delta = 0 the moments are geometric, n_j = X^(j-1) n_1, and the six rows hold identically on the
surface Pi = {Delta = 0, T = X, s = 2, b = 0, n_0 = n_1/X} (D, X free).  A place of the source curve with
Delta = 0 is a point where the curve leaves Pi.  Blow-up coordinates (own choice):

    k = (4X^3 - 9X^2 + 5X + t) / d0,  d0 = 6X^2 - 15X + 10     (so Delta = t exactly),
    D = X (1 + z),  T = X + t W,  s = 2 + t F,  b = t B,  c = y / X,
    n_0 := n_1 (1 + t H) / X   together with   Yeq:  X * sum theta_j c^j n_j - n_1 (1 + t H) = 0.

With this n_0 every row vanishes at t = 0 for all values of the other unknowns, so rows = t * G with G
polynomial.  The system  G_1..G_6 (t = 0), Yeq (t = 0) = n_1 * P(y),  P(y) = sum theta_j y^j - 1,
has 7 equations in the 7 unknowns (X, z, y, W, F, B, H).  At a solution with invertible Jacobian the
implicit function theorem gives one smooth germ of the six rows with Delta = t a local parameter, i.e. a
place of the curve with v(Delta) = 1 (membership in the source curve: quoted coverage, guards below).
This writes the polynomials (cleared of the unit denominators d0 and X) for msolve and for the verifier.
"""
import json
import os
import sys
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from model import moments, k as K, X, THETA  # noqa: E402

t, z, y, W, F, B, H = sp.symbols('t z y W F B H')
d0 = 6 * X**2 - 15 * X + 10
kexpr = (4 * X**3 - 9 * X**2 + 5 * X + t) / d0


def build():
    n = moments()
    # first-order expansion in t of n_j(k(t), X)
    nn = [None]
    for j in range(1, 7):
        n0j = sp.together(n[j].subs(K, (4 * X**3 - 9 * X**2 + 5 * X) / d0))
        n1j = sp.together(sp.diff(n[j], K).subs(K, (4 * X**3 - 9 * X**2 + 5 * X) / d0) / d0)
        nn.append((sp.cancel(n0j * d0**4), sp.cancel(n1j * d0**4)))   # times d0^4: polynomials
    for j in range(1, 7):
        assert sp.denom(nn[j][0]) == 1 and sp.denom(nn[j][1]) == 1
        # geometric at t = 0
        assert sp.expand(nn[j][0] - X**(j - 1) * nn[1][0]) == 0
    nj = [None] + [nn[j][0] + t * nn[j][1] for j in range(1, 7)]   # d0^4 * n_j  to first order
    D = X * (1 + z)
    T = X + t * W
    s = 2 + t * F
    b = t * B
    # rows times X (n_0 = n_1 (1+tH)/X) ; c = y/X  -> multiply by X^6 later
    n0X = nj[1] * (1 + t * H)          # = X * n_0
    c = y / X
    nnX = [n0X] + [X * nj[j] for j in range(1, 7)]   # X * n_j
    rho = [None] * 7
    for j in range(1, 7):
        rho[j] = j * T * nnX[j - 1] - ((j + 2) - s) * nnX[j]
    rho[0] = sum(THETA[j] * c**j * rho[j] for j in range(1, 7))
    rows = [j * D * rho[j - 1] - (j + 1) * rho[j] - b * nnX[j] for j in range(1, 7)]
    G = []
    for r in rows:
        r = sp.expand(r * X**6)
        Pr = sp.Poly(r, t)
        assert Pr.coeff_monomial(1) == 0, 'row does not vanish at t = 0'
        g = sp.expand(Pr.coeff_monomial(t))
        G.append(g)
    Pq = sum(THETA[j] * y**j for j in range(1, 7)) - 1
    return G, Pq


def guards():
    """Polynomials that must be units at the places counted (case A of the pure crossing)."""
    return {
        'X': X, 'X-1': X - 1, 'd0': d0, 'z': z, '1+z': 1 + z, 'y': y,
        'k_num': 4 * X**2 - 9 * X + 5,            # k = 0 off X = 0
        'k-1_num': 4 * X**3 - 15 * X**2 + 20 * X - 10,
    }


if __name__ == '__main__':
    G, Pq = build()
    out = {'G': [str(g) for g in G], 'P': str(Pq)}
    for i, g in enumerate(G):
        Pg = sp.Poly(g, X, z, y, W, F, B, H)
        print('G%d' % (i + 1), 'terms', len(Pg.terms()), 'deg', Pg.total_degree(),
              'degs', [Pg.degree(v) for v in (X, z, y, W, F, B, H)])
    with open(os.path.join(HERE, 'pure_system.json'), 'w') as f:
        json.dump(out, f)


def reduced_system():
    """G_i divided by their content in Q[X] (powers of X, X-1, 4X-5: units at the places counted),
    and P(y).  Returns (list of 7 polynomials, contents)."""
    from functools import reduce
    G, Pq = build()
    out, conts = [], []
    for g in G:
        Pg = sp.Poly(g, z, y, W, F, B, H)
        cont = reduce(sp.gcd, [sp.Poly(cf, X).as_expr() for cf in Pg.coeffs()])
        out.append(sp.expand(sp.cancel(g / cont)))
        conts.append(sp.factor(cont))
    return out + [Pq], conts


def n1_pure():
    n = moments()
    return sp.factor(sp.cancel(n[1].subs(K, (4 * X**3 - 9 * X**2 + 5 * X) / d0) * d0**4))


def msolve_input(p, path, extra_guards=()):
    eqs_, conts = reduced_system()
    g = 1
    for name, gg in guards().items():
        g = g * gg
    g = g * sp.numer(sp.together(n1_pure()))
    for gg in extra_guards:
        g = g * gg
    S0 = sp.Symbol('S0')
    allp = eqs_ + [sp.expand(S0 * g - 1)]
    gens = (W, F, B, H, S0, y, z, X)
    lines = []
    for e in allp:
        Pe = sp.Poly(e, *gens)
        terms = []
        for mon, cf in zip(Pe.monoms(), Pe.coeffs()):
            c_ = int(cf) % p
            if c_ == 0:
                continue
            m = '*'.join(('%s^%d' % (v, d) if d > 1 else str(v)) for v, d in zip(gens, mon) if d)
            terms.append(str(c_) + ('*' + m if m else ''))
        s = '+'.join(terms)
        assert '(' not in s and ')' not in s
        lines.append(s)
    with open(path, 'w') as f:
        f.write(','.join(str(v) for v in gens) + '\n%d\n' % p + ',\n'.join(lines) + '\n')
    return gens
