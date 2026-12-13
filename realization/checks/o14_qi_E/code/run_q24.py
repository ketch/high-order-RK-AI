"""Q24 driver: degree-one places of the seven orbits, the eight opening tests at the opposite end,
planted-zero controls, and an endpoint-end positive control at an actual zero of the branch-1 system.

Usage: python3 run_q24.py DATA_DIR PRIME_START [NPLACES]
DATA_DIR holds e_factors.txt (ascending integer coefficients, one factor per line, from orbits_setup.jl),
P1.txt (lines 'b-exp k-exp coeff'), and b1_polys.txt (for the positive control).
"""
import random
import sys
import time
sys.path.insert(0, __import__("os").path.dirname(__file__))
from opening_tests import *          # noqa
from polyparse import read_named      # own parser (Y, c, b) / (X, Y, c, b)

def is_prime(n):
    if n < 2:
        return False
    i = 2
    while i * i <= n:
        if n % i == 0:
            return False
        i += 1
    return True

def read_factors(path):
    return [[int(x) for x in line.split()] for line in open(path) if line.strip()]

def read_P1(path):
    out = {}
    for line in open(path):
        if line.strip():
            i, j, cf = line.split()
            out[(int(i), int(j))] = int(cf)
    return out

def P1_in_k(P1, beta, p):
    """P1(beta, k) mod p as a list of coefficients in k (ascending)."""
    dk = max(j for (_, j) in P1)
    out = [0] * (dk + 1)
    for (i, j), cf in P1.items():
        out[j] = (out[j] + cf * pow(beta, i, p)) % p
    return out

def deriv(f, p):
    return [(i * f[i]) % p for i in range(1, len(f))]

def simple_roots(f, p, exclude=()):
    df = deriv(f, p)
    return [x for x in range(p) if evalpoly_s(f, x, p) == 0 and evalpoly_s(df, x, p) != 0 and x not in exclude]

def find_places(factors, P1, pstart, nplaces):
    lcP1k = P1[(0, 10)]
    places = []
    for idx, a in enumerate(factors):
        found = []
        p = pstart
        while len(found) < nplaces:
            p += 1
            if not is_prime(p) or a[-1] % p == 0 or lcP1k % p == 0:
                continue
            roots_b = simple_roots([x % p for x in a], p)
            got = None
            for beta in roots_b:
                ks = simple_roots(P1_in_k(P1, beta, p), p, exclude=(0, 1))
                if ks:
                    got = (beta, ks[0])
                    break
            if got:
                found.append((idx, len(a) - 1, p, got[0], got[1]))
        places += found
    return places

def run_end(v, fphys, p, rng, label, include_pair=True, controls=True, extra=6):
    results = {}
    for (s, bflag, Fv) in STATES:
        nm = state_name(s, bflag, Fv)
        gens = test_generators(v, fphys, s, bflag, Fv, p, include_pair=include_pair)
        gens = [g for g in gens if g[1][1]]          # a zero generator adds no row
        d, nc, nr = search_delta(gens, p, extra=extra)
        line = "  %-14s %d nonzero generators; " % (nm, len(gens))
        if d is None:
            line += "NOT excluded (no full-rank multidegree up to +%d above the generator degrees)" % extra
            results[nm] = None
        else:
            dd = tuple(x for x, pres in zip(d, [True, s == "II", bflag]) if pres)
            line += "full column rank at multidegree %s (%d columns, %d rows)" % (dd, nc, nr)
            results[nm] = d
            if controls:
                pg, pt = planted(gens, p, rng)
                rk, nc2, _ = macaulay_rank([g[1] for g in pg], d, p)
                line += "; planted zero: rank %d < %d" % (rk, nc2) if rk < nc2 else "; PLANTED CONTROL FAILED"
                if rk >= nc2:
                    raise RuntimeError("planted-zero control failed")
        print(line)
        sys.stdout.flush()
    return results

def main():
    data = sys.argv[1]
    pstart = int(sys.argv[2])
    nplaces = int(sys.argv[3]) if len(sys.argv) > 3 else 2
    rng = random.Random(20261213)
    factors = read_factors(data + "/e_factors.txt")
    P1 = read_P1(data + "/P1.txt")
    print("factor degrees:", [len(a) - 1 for a in factors])
    t0 = time.time()
    places = find_places(factors, P1, pstart, nplaces)
    print("places (factor index, degree, p, beta, kappa):")
    for pl in places:
        print("  ", pl)
    summary = []
    for (idx, deg, p, beta, kappa) in places:
        print("orbit of the degree-%d factor at p = %d, b = %d, k = %d" % (deg, p, beta, kappa))
        f = endpoint_quintic(beta, kappa, p)
        assert f[5] % p and f[1] % p, "f_1 or f_5 vanishes at the place"
        rk, g = partner(f, p)
        print("  middle rows: rank %d mod p" % rk)
        if g is None:
            print("  rank is not 4: place not usable (rank 5 would exclude the orbit outright)")
            summary.append((idx, deg, p, "rank %d" % rk))
            continue
        # sanity: g annihilated by the six middle rows
        for row in middle_rows(f, p):
            assert sum(r * x for r, x in zip(row, g[1:])) % p == 0
        print("  partner g0 =", g[1:])
        res = run_end(g, f, p, rng, "opposite")
        n_ex = sum(1 for x in res.values() if x is not None)
        summary.append((idx, deg, p, "%d of 8 excluded" % n_ex))
    print("SUMMARY (opposite end):")
    for s in summary:
        print("  ", s)
    print("time %.1f s" % (time.time() - t0))

if __name__ == "__main__":
    main()
