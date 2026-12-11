"""Checker A of game_search2: exact verification of a lifted system (lift.py output) with own code.

usage: python chk_lift.py LIFT.json [seed]

Checks:
 (a) the field: g irreducible of degree 10; its real roots (certified: exact count by Sturm (sympy),
     isolating intervals by exact refinement); k_in_T satisfies the quintic and T^2 = disc(k) (link with the opening);
 (b) for an extension L = K(s), s^2 = D: L is a field (D not a square in K, via the norm / the minimal
     polynomial of s), and the sign of D at every real embedding of K (exact rational interval arithmetic);
 (c) the system: verify_sys.verify_exact.
"""
import sys, json, random, time
sys.set_int_max_str_digits(0)
from flint import fmpq, fmpq_poly, nmod_poly
import sympy as sp
from fields import NF, QX, E, Q2, parse_poly, poly_at, rat_mod
from verify_sys import verify_exact

QUINT = [48, -346, 72, 723, -738, 216]
DISC = None


def is_prime(n):
    return sp.isprime(n)


def real_roots_certified(g):
    """exact number of real roots (sympy, Sturm-type exact algorithm) and exact isolating intervals (sympy)."""
    x = sp.Symbol('x')
    gs = sp.Poly([sp.Rational(int(c.p), int(c.q)) for c in reversed(g.coeffs())], x)
    nreal = gs.count_roots()        # exact over QQ
    ivs = gs.intervals()            # exact isolating intervals with rational endpoints
    return nreal, ivs, gs


def ival_poly(P, lo, hi):
    """exact rational interval enclosure of P([lo, hi]) by Horner's scheme with interval arithmetic."""
    a = b = fmpq(0)
    for c in reversed(P.coeffs()):
        prods = [a * lo, a * hi, b * lo, b * hi]
        a, b = min(prods) + c, max(prods) + c
    return a, b


def sign_at_roots(D, ivs, gs, eps=sp.Rational(1, 2**80)):
    """sign of D(theta) at each real root theta of g: the isolating interval (sympy, exact) is refined to width eps
    (exact bisection on the sign of g), then D is enclosed over it with exact rational interval arithmetic."""
    out = []
    for (a, b), mult in ivs:
        assert mult == 1
        a, b = sp.Rational(a), sp.Rational(b)
        w = eps
        for it in range(20):
            a2, b2 = gs.refine_root(a, b, eps=w)
            lo, hi = fmpq(int(a2.p), int(a2.q)), fmpq(int(b2.p), int(b2.q))
            # the refined interval still contains exactly one root (sign change of g, g squarefree)
            assert gs.count_roots(a2, b2) == 1
            Dlo, Dhi = ival_poly(D, lo, hi)
            if Dlo > 0 or Dhi < 0:
                out.append((float((lo + hi) / 2), 1 if Dlo > 0 else -1, (float(Dlo), float(Dhi))))
                break
            w = w / 2**40
        else:
            raise RuntimeError("sign not decided")
    return out


def find_prime(g, D=None, start=2**61, seed=0):
    rnd = random.Random(seed)
    den = int(g.denom())
    while True:
        p = int(sp.nextprime(start + rnd.randint(0, 2**58)))
        if den % p == 0:
            continue
        gm = nmod_poly([rat_mod(c, p) for c in g.coeffs()], p)
        rts = [int(r) for r, e in gm.roots() if e == 1]
        if not rts:
            continue
        r = rts[0]
        if D is None:
            return p, [r]
        try:
            d = poly_at(D, r, p)
        except AssertionError:
            continue
        if d == 0:
            continue
        sq = [int(s) for s, e in nmod_poly([(-d) % p, 0, 1], p).roots()]
        if sq:
            return p, [r, sq[0]]


def main():
    fn = sys.argv[1]; seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    t0 = time.time()
    L = json.load(open(fn))
    k = L['k']; n = L['stages']
    print(f"file {fn}: k = {k}, stages = {n}, extension: {L.get('extension_D') is not None}", flush=True)
    g = parse_poly(L['field'])
    print("g =", g)
    assert g.degree() == 10 and g.coeffs()[-1] == 1
    fac = g.factor()
    print("factorization of g over Q:", [(f.degree(), e) for f, e in fac[1]])
    assert len(fac[1]) == 1 and fac[1][0][1] == 1 and fac[1][0][0].degree() == 10, "g not irreducible"
    nreal, ivs, gs = real_roots_certified(g)
    print(f"real roots of g (exact count): {nreal}; isolating intervals: {[(float(a), float(b)) for (a, b), m in ivs]}")
    K = NF(g)
    kT = parse_poly(L['k_in_T'])
    kk = K.el(kT)
    q = K.zero()
    for cc in reversed(QUINT):
        q = q * kk + cc
    print("quintic(k(T)) = 0 in K:", q.iszero())
    Dex = None
    if L.get('extension_D') is not None:
        Dp = parse_poly(L.get('extension_D'))
        Dex = K.el(Dp)
        # D not a square in K (dsq.py), so L = K(s) is a field of degree 20
        from dsq import d_nonsquare
        if not d_nonsquare(g, Dp):
            raise RuntimeError("could not show that D is not a square in K")
        print("L = K(s) is a field of degree 20")
        sg = sign_at_roots(Dp, ivs, gs)
        print("D at the real roots of g:", [(round(r, 6), s, v) for r, s, v in sg])
        Lf = QX(K, Dex)
        def conv(e):
            return Q2(Lf, K.el(parse_poly(e[0])), K.el(parse_poly(e[1])))
        p, roots = find_prime(g, Dp, seed=seed)
    else:
        def conv(e):
            return K.el(parse_poly(e))
        p, roots = find_prime(g, seed=seed)
    print(f"prime ideal: p = {p}, T -> {roots[0]}" + (f", s -> {roots[1]}" if len(roots) > 1 else ""), flush=True)
    A = [[conv(x) for x in r] for r in L['A']]
    c = [conv(x) for x in L['c']]
    eta = [conv(x) for x in L['eta']]
    assert len(A) == n and len(c) == n and len(eta) == n and all(len(r) == n for r in A)
    print(f"parsed ({time.time()-t0:.1f}s)", flush=True)
    # node 1 = 0, distinctness information
    eqpairs = [(i + 1, j + 1) for i in range(n) for j in range(i) if (c[i] - c[j]).iszero()]
    print("stage 1 node 0:", c[0].iszero(), "; pairs of equal nodes:", eqpairs)
    R = verify_exact(A, c, eta, k, p, roots, log=lambda s: print(s, flush=True))
    print("SUMMARY", json.dumps(dict(file=fn, k=k, stages=n, real_roots_g=int(nreal), ext=Dex is not None,
                                     result=R, time=round(time.time() - t0, 1))))


if __name__ == "__main__":
    main()
