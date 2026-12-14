"""Exclude every orbit of logs/orbits.json by the eight opening tests at the right end, at a
degree-one place (lem:place), with own code (opening_tests.py).

Usage: python exclude_orbits.py START_PRIME [MAX_PLACES_PER_PRIME]

For each orbit (m, a(beta), H(lambda)):
  * prime p >= START_PRIME with lc(a), lc(H) units mod p;
  * lambda0: a simple root of H mod p, lambda0 not in {0, 1};
  * gcd(a(beta), P_m(beta, lambda0)) mod p of degree one, root beta0 (with lc(a) a unit, beta is
    integral at the place and reduces to beta0);
  * the six middle rows at (beta0, lambda0): rank 5 -> no partner (excluded), rank 4 -> g = signed
    4x4 cofactors of four rows with a nonzero 4x4 minor (the reduction of the partner over L);
  * psi = J f (physical f_i = lambda0^(5-i) fbar_i(beta0));
  * all eight tests certified by a full-column-rank Macaulay matrix mod p.
"""
import sys, json, time, itertools
from math import factorial
import flint
from opening_tests import Field, run_tests

T0 = time.time()
def log(*a):
    print(*a, flush=True)

start = int(sys.argv[1]) if len(sys.argv) > 1 else 2003
maxpl = int(sys.argv[2]) if len(sys.argv) > 2 else 3
orbits = json.load(open('../logs/orbits.json'))
def parse(s, names):
    import sympy as sp
    syms = sp.symbols(names)
    e = sp.expand(sp.sympify(s.replace('^', '**'), locals=dict(zip(names, syms))))
    return sp.Poly(e, *syms)
PmPoly = {m: parse(open('../logs/P%d.txt' % m).read(), ('b', 'l')) for m in (1, 2)}
PmTerms = {m: [(mon, int(c)) for mon, c in PmPoly[m].terms()] for m in (1, 2)}

def primes_from(n):
    k = n
    while True:
        if flint.fmpz(k).is_prime():
            yield k
        k += 1

def fbar_mod(m, beta, p):
    inv = lambda a: pow(a % p, p - 2, p)
    c = [0] * 6
    c[m] = 1
    for i in range(m, 5):
        c[i + 1] = c[i] * (i - 5) * (i + 8 - beta) % p * inv((i + 1) * (i + 1 - m)) % p
    return c

def moment_matrix_mod(f, p):
    inv = lambda a: pow(a % p, p - 2, p)
    F = [factorial(k) % p for k in range(40)]
    rows = []
    for (a, d) in [(0, 1), (1, 1), (2, 1), (0, 2), (1, 2), (0, 3)]:
        row = []
        for j in range(1, 6):
            s = 0
            for i in range(1, 6):
                if f[i] == 0:
                    continue
                n = i + d + a
                s += f[i] * F[i] * inv(F[i + d]) % p * F[n] * F[j] % p * inv(F[n + j + 1])
            row.append(s % p)
        rows.append(row)
    return rows

def partner_mod(M, p):
    Mm = flint.nmod_mat(M, p)
    rk = Mm.rank()
    if rk != 4:
        return rk, None
    for R4 in itertools.combinations(range(6), 4):
        sub = [M[r] for r in R4]
        cof = []
        for k in range(5):
            mm = flint.nmod_mat([[row[c] for c in range(5) if c != k] for row in sub], p)
            cof.append(int(mm.det()) * (-1) ** k % p)
        if any(cof):
            # check kernel of all six rows
            assert all(sum(M[r][c] * cof[c] for c in range(5)) % p == 0 for r in range(6))
            return rk, (R4, cof)
    return rk, None

results = []
for o in orbits:
    m = o['m']
    a = parse(o['a'], ('b',))
    H = parse(o['H'], ('l',))
    acoef = [int(c) for c in a.all_coeffs()][::-1]   # low to high
    hcoef = [int(c) for c in H.all_coeffs()][::-1]
    done = None
    tried = 0
    for p in primes_from(start):
        if acoef[-1] % p == 0 or hcoef[-1] % p == 0:
            continue
        Hp = flint.nmod_poly(hcoef, p)
        roots = [(-int(fa.coeffs()[0]) * pow(int(fa.coeffs()[1]), p - 2, p)) % p
                 for fa, e in Hp.factor()[1] if fa.degree() == 1 and e == 1]
        roots = [r for r in roots if r not in (0, 1)]
        ap = flint.nmod_poly(acoef, p)
        npl = 0
        for l0 in roots:
            if npl >= maxpl:
                break
            # P_m(beta, l0) mod p as a polynomial in beta
            deg_b = max(mon[0] for mon, c in PmTerms[m])
            cb = [0] * (deg_b + 1)
            for mon, c in PmTerms[m]:
                cb[mon[0]] = (cb[mon[0]] + c * pow(l0, mon[1], p)) % p
            g = ap.gcd(flint.nmod_poly(cb, p))
            if g.degree() != 1:
                continue
            gc = g.coeffs()
            b0 = (-int(gc[0]) * pow(int(gc[1]), p - 2, p)) % p
            npl += 1
            fb = fbar_mod(m, b0, p)
            f = [0] + [pow(l0, 5 - i, p) * fb[i] % p for i in range(1, 6)]
            M = moment_matrix_mod(f, p)
            rk, part = partner_mod(M, p)
            entry = {'m': m, 'a': o['a'][:60], 'degH': o['degH'], 'p': p, 'beta0': b0, 'lambda0': l0, 'rank6': rk}
            if rk == 5:
                entry['excluded'] = 'no partner (moment rank 5)'
                done = entry
                break
            if part is None:
                continue
            R4, gcof = part
            v = [0] + gcof
            psi = [0] * 8          # J f
            for i in range(1, 6):
                psi[i + 1] = f[i] * pow(i + 1, p - 2, p) % p
            F = Field(p)
            res = run_tests(F, v, psi, cap=12)
            entry['tests'] = {k: (list(vv[0]), vv[1]) if vv else None for k, vv in res.items()}
            if all(vv is not None for vv in res.values()):
                entry['excluded'] = 'all eight tests certified'
                done = entry
                break
            else:
                log('   place (p, beta0, lambda0) = (%d, %d, %d): some test not certified: %s' %
                    (p, b0, l0, [k for k, vv in res.items() if vv is None]))
        if done:
            break
        tried += 1
        if tried > 30:
            break
    if done is None:
        log('ORBIT NOT EXCLUDED: m=%d a=%s degH=%d' % (m, o['a'][:60], o['degH']))
        results.append({'m': m, 'a': o['a'][:60], 'degH': o['degH'], 'excluded': None})
    else:
        results.append(done)
        log('m=%d a=%-45s degH=%4d  place (p, beta0, lambda0) = (%d, %d, %d)  rank6=%d  %s  D: %s' % (
            m, o['a'][:45], o['degH'], done['p'], done['beta0'], done['lambda0'], done['rank6'], done['excluded'],
            ' '.join('%s:%s' % (k.replace(' ', ''), ''.join(map(str, vv[0]))) for k, vv in done.get('tests', {}).items())))
json.dump(results, open('../logs/exclusions_%d.json' % start, 'w'), indent=1)
n_ex = sum(1 for r_ in results if r_.get('excluded'))
log('orbits: %d, excluded: %d; time %.1f s' % (len(results), n_ex, time.time() - T0))
