"""Exclude complete physical scale fibres of the three backward B opening curves."""
import sys
import sympy as sp

from ia_curve import build
from backward import setup
from round3_singular_ia import clear
from algebra import factor_a, value, at_a, linear_places
from algebraic import Fibre
from exceptional_elim import polynomial, test_scale
from shape import a, b, pol
from ordinary_rank import strip


def rows(state):
    if state == 'Ia':
        moments, s, beta, P, Q, _, _ = build()
        n, nden = clear([moments[j] for j in range(7)])
        pars, pden = clear([sp.Symbol('b'), s, beta])
        guard = a*b*(a-1)*(b-1)*(a-b)*nden*pden
        return n, pars+[pden], P, Q, guard
    _, pars, n, P, Q, _ = setup(state)
    t, _, _, u = pars
    guard = b*t*u*(t-b*u)*a*(a-1)
    if state == 'Ib':
        guard *= (2*a*a-6*a+5)*(2*a-5)*(b-a)*(t-a*u)
    else:
        assert state == 'IIa'
        guard *= (6*a*a-15*a+10)*(a-2)
    return n, pars, P, Q, guard


def test_orbit(state, scale, H, f, g, guard, n, pars):
    for p in sp.primerange(1009, 2800):
        p = int(p)
        for z in linear_places(H, p):
            F, G = [polynomial(at_a(row, z, p), p) for row in (f, g)]
            if F.degree() != f.deg()[1] and G.degree() != g.deg()[1]:
                continue
            roots = F.gcd(G)
            if roots.degree() != 1:
                continue
            D = -int(roots.monic().nth(0)) % p
            if not value(guard, z, D, p):
                continue
            # A monic linear scale equation retains the fixed physical scale at the place.
            verdict = test_scale(p,z,D,n,[-scale,pol(1)],[pol(0)],pars,
                                 node_value=z if state == 'Ia' else D)
            if verdict and verdict[0].startswith('trace nonzero'):
                print('[X] base orbit degree',H.deg()[0],
                      'simple place, unique node, membership passes, trace unit',p,z,D)
                return
    raise AssertionError((state, H.deg()[0]))


def run(state, scale):
    n, pars, P, Q, guard = rows(state)
    f, g = [strip(sum((v*scale**i for i,v in enumerate(row)),pol(0)),guard)
            for row in (P,Q)]
    print('[X]',state,'fixed scale',scale,'equation bidegrees',f.deg(),g.deg())
    R = f.op(b'r',g)
    assert R
    for H, multiplicity in factor_a(R):
        if not guard.rem(H):
            continue
        if H.deg()[0] <= 8:
            K = Fibre(H)
            if K.strip(K.gcd([f,g]),[guard]).degree() <= 0:
                print('[X] base',H,'multiplicity',multiplicity,'has empty guarded fibre')
                continue
        test_orbit(state,scale,H,f,g,guard,n,pars)


if __name__ == '__main__':
    run(sys.argv[1], pol(sys.argv[2]))
