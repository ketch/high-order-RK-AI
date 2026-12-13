"""Q24 controls at the endpoint end (v = f, the endpoint quintic):
 (1) the eight tests at the endpoint end without the F2 pairing row (comparison with the author's and check B's
     reports: not all excluded at b = 6 and at the orbits of degrees 3 and 10);
 (2) an actual zero: at a place of the degree-10 orbit with an F_p-rational point (c, Y, X) of the branch-1
     system W = D = E = D_Y(X) = Delta = 0 (b1_polys.txt, units of the central node), the II-beta F2 generators
     at the endpoint end, evaluated at the physical nodes (k c, k Y, k X), must all vanish.
Usage: python3 control_q24.py DATA_DIR PRIME_START
"""
import sys, random
sys.path.insert(0, __import__("os").path.dirname(__file__))
from run_q24 import *                 # noqa
from polyparse import read_named

def evalpoly4(P, pt, p):
    s = 0
    for e, cf in P.items():
        t = cf % p
        for x, k in zip(pt, e):
            t = t * pow(x, k, p) % p
        s += t
    return s % p

def main():
    data, pstart = sys.argv[1], int(sys.argv[2])
    rng = random.Random(7)
    factors = read_factors(data + "/e_factors.txt")
    P1 = read_P1(data + "/P1.txt")
    # (1) endpoint end, one place per orbit
    places = find_places(factors, P1, pstart, 1)
    for (idx, deg, p, beta, kappa) in places:
        f = endpoint_quintic(beta, kappa, p)
        print("endpoint end, degree-%d orbit, p = %d, b = %d, k = %d (F2 tests without the pairing row)" % (deg, p, beta, kappa))
        run_end(f, f, p, rng, "endpoint", include_pair=False, controls=False, extra=3)
    # (2) actual zero at the degree-10 orbit
    P = read_named(data + "/b1_polys.txt", vars=("X", "Y", "c", "b"))
    W, D, E, Xr, Dl = P["W"], P["Ds"], P["Es"], P["Xr"], P["V"]
    a10 = [a for a in factors if len(a) - 1 == 10][0]
    p = pstart
    while True:
        p += 1
        if not is_prime(p) or a10[-1] % p == 0 or P1[(0, 10)] % p == 0:
            continue
        found = None
        for beta in simple_roots([x % p for x in a10], p):
            ks = simple_roots(P1_in_k(P1, beta, p), p, exclude=(0, 1))
            if not ks:
                continue
            Wc = [0] * 22
            for e, cf in W.items():
                Wc[e[2]] = (Wc[e[2]] + cf * pow(beta, e[3], p)) % p
            for c in range(1, p):
                if evalpoly_s(Wc, c, p):
                    continue
                for Yv in range(1, p):
                    if Yv == c or evalpoly4(D, (0, Yv, c, beta), p) or evalpoly4(E, (0, Yv, c, beta), p):
                        continue
                    for Xv in range(p):
                        if evalpoly4(Xr, (Xv, Yv, c, beta), p) == 0 and evalpoly4(Dl, (Xv, Yv, c, beta), p) == 0:
                            found = (beta, ks[0], c, Yv, Xv)
                            break
                    if found: break
                if found: break
            if found: break
        if found:
            break
    beta, kappa, c, Yv, Xv = found
    print("actual zero of the branch-1 system: p = %d, b = %d, (c, Y, X) = (%d, %d, %d) in units of k = %d" % (p, beta, c, Yv, Xv, kappa))
    f = endpoint_quintic(beta, kappa, p)
    pt = ((1, kappa * c % p), (1, kappa * Yv % p), (1, kappa * Xv % p))
    for (s, bflag, Fv) in STATES:
        gens = test_generators(f, f, s, bflag, Fv, p, include_pair=False)
        vals = [(n, eval_form(G, pt, p)) for n, G in gens]
        nz = [n for n, v in vals if v]
        print("  %-14s generators nonzero at the point: %s" % (state_name(s, bflag, Fv), nz if nz else "none (all vanish)"))

if __name__ == "__main__":
    main()
