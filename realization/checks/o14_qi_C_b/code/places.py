"""Check C-b, step 4 (workstation, python-flint 0.9): exclusion of every critical fibre and of the five sections.

Usage: python places.py W MODE
  MODE = critical : small factors of R_D, R_T exactly over Q[D]/(g); large factors at simple places
  MODE = sections : D = 2, D+T = 0, T = 2D, D = 2T, D+T = 1
  MODE = controls : positive control (round-5 eliminant F: tau = 0 at exactly one point above each sampled root)
                    and negative controls (random points of C: tau != 0)
Lifting argument (NOTES.md): at a simple root D0 (mod p) of an irreducible base factor, with the
node polynomial C(D0, .) of full degree, a linear residue gcd for the node, guards and the leading
coefficient of P units, every characteristic-zero point above the lifted root reduces to the residue
node and to a root of the residue scale gcd; rank 4, det H, and (membership fails or tau != 0) at the
residue then hold at the lifted point.
"""
import random
import sys
import time
import flint
from opp import Field, load_source, ev2, evpar, scale_poly, poly_in_T, deriv_dict, trace_test

W = sys.argv[1]
MODE = sys.argv[2]
Pd, Qd, Cd, par = load_source(W)
x = flint.fmpq_poly([0, 1])
PRIMES = [int(q) for q in [100003, 100019, 100043, 100049, 100057, 100069, 100103, 100109, 100129, 100151,
                           100153, 100169, 100183, 100189, 100193, 100207, 100213, 100237, 100267, 100271,
                           100279, 100291, 100297, 100313, 100333, 100343, 100357, 100361, 100363, 100379]]
FAILS = []


def say(*a):
    print(*a, flush=True)


# ---------------------------------------------------------------- number field Q[x]/(g)
class NF:
    def __init__(self, g):
        self.g = flint.fmpq_poly(g)

    def red(self, a):
        return flint.fmpq_poly(a) % self.g

    def inv(self, a):
        d, s, t = flint.fmpq_poly(a).xgcd(self.g)
        assert d.degree() == 0 and not d.is_zero()
        return (s / d.coeffs()[0]) % self.g

    # polynomials over K: lists of fmpq_poly, index = degree
    def strip(self, A):
        A = [self.red(a) for a in A]
        while A and A[-1].is_zero():
            A.pop()
        return A

    def rem(self, A, Bp):
        A, Bp = self.strip(A), self.strip(Bp)
        ib = self.inv(Bp[-1])
        while len(A) >= len(Bp):
            q = self.red(A[-1] * ib)
            sh = len(A) - len(Bp)
            for i, b in enumerate(Bp):
                A[sh + i] = self.red(A[sh + i] - q * b)
            A = self.strip(A)
        return A

    def monic(self, A):
        A = self.strip(A)
        il = self.inv(A[-1])
        return [self.red(a * il) for a in A]

    def gcd(self, A, Bp):
        A, Bp = self.strip(A), self.strip(Bp)
        while Bp:
            A, Bp = Bp, self.rem(A, Bp)
        return self.monic(A) if A else A

    def ev(self, A, r):
        acc = flint.fmpq_poly(0)
        for a in reversed(A):
            acc = self.red(acc * r + a)
        return acc

    def divlin(self, A, r):
        """A / (T - r), exact (synthetic division; the remainder must vanish)."""
        A = self.strip(A)
        n = len(A) - 1
        out = [None] * n
        out[n - 1] = A[n]
        for k in range(n - 1, 0, -1):
            out[k - 1] = self.red(A[k] + r * out[k])
        assert self.red(A[0] + r * out[0]).is_zero()
        return self.strip(out)


def C_over_K(K, Dx, Tx):
    """C(Dx, Tx) as a polynomial in T over K (Dx in K, Tx = None means T stays the variable)."""
    deg = max(j for (i, j) in Cd)
    A = [flint.fmpq_poly(0) for _ in range(deg + 1)]
    for (i, j), v in Cd.items():
        A[j] = A[j] + v * Dx ** i
    return K.strip(A)


def dict_over_K(K, dct, Dx):
    deg = max(j for (i, j) in dct)
    A = [flint.fmpq_poly(0) for _ in range(deg + 1)]
    for (i, j), v in dct.items():
        A[j] = A[j] + v * Dx ** i
    return K.strip(A)


def scale_over_K(K, PQd, Dx, Tx):
    deg = max(i for (i, j, k) in PQd)
    A = [flint.fmpq_poly(0) for _ in range(deg + 1)]
    for (i, j, k), v in PQd.items():
        A[i] = A[i] + v * Dx ** j * Tx ** k
    return K.strip(A)


# ---------------------------------------------------------------- residue place test
def residue_scales_and_test(F, D0, T0, tag):
    """All roots of the residue scale gcd at (D0, T0); trace test at each. Returns (ok, info)."""
    p = F.p
    for g in (D0, (D0 - 1) % p, T0, (T0 - 1) % p, (D0 - T0) % p):
        if g == 0:
            return False, 'guard vanishes at the residue point'
    Pb, Qb = scale_poly(Pd, D0, T0, p), scale_poly(Qd, D0, T0, p)
    if Pb.degree() != 6:
        return False, 'P drops degree'
    G = Pb.gcd(Qb)
    if G.degree() < 1:
        return True, 'scale gcd one at the residue: no common scale at all'
    fl = G.factor()[1]
    if any(h.degree() > 1 for h, e in fl):
        return False, 'scale gcd has a nonlinear factor over F_p'
    roots = [lin_root(h, p) for h, e in fl]
    out = []
    for c0 in roots:
        if c0 == 0:
            return False, 'residue scale zero'
        r = trace_test(F, par, D0, T0, c0)
        if not r.get('E_zero') or not r.get('moments_ok'):
            say('   !! source identity fails at residue point', tag, p, D0, T0, c0, r)
            FAILS.append(('source identity', tag))
            return False, 'source identity fails'
        if r['rank4'] != 4 or not r.get('detH'):
            return False, f'rank {r["rank4"]} or det H zero at residue'
        if not r.get('excluded'):
            return False, f'tau zero at residue (c0 = {c0})'
        out.append((c0, r['reason'], r.get('tau')))
    return True, f'scale gcd degree {G.degree()} (factors {[(h.degree(), e) for h, e in fl]}); ' + \
        '; '.join(f'c0={c} {why} tau={tv}' for c, why, tv in out)


def lin_root(h, p):
    co = h.coeffs()
    return (-int(co[0])) * pow(int(co[1]), -1, p) % p


def evq(poly, x0, p):
    """value mod p of a polynomial with rational coefficients at the residue x0"""
    acc = 0
    for v in reversed(poly.coeffs()) if poly.degree() >= 0 else []:
        q = flint.fmpq(v)
        acc = (acc * x0 + int(q.p) * pow(int(q.q), -1, p)) % p
    return acc


def simple_roots(h, p):
    hp = flint.nmod_poly([int(v) % p for v in h.coeffs()], p)
    if hp.degree() != h.degree():
        return []
    dh = hp.derivative()
    return [int(r) for r, e in hp.roots() if e == 1 and int(dh(r)) != 0]


def place_critical(h, X, want, lcfactor=False):
    """Simple places of the base factor h for the critical fibre of C_X."""
    CX = deriv_dict(Cd, X)
    found = 0
    for p in PRIMES:
        F = Field(p)
        for D0 in simple_roots(h, p):
            Cb = poly_in_T(Cd, D0, p)
            Xb = poly_in_T(CX, D0, p)
            if lcfactor:
                if Cb.degree() != 17:
                    continue
                G = Cb.gcd(Xb)
                if G.degree() == 0:
                    say(f'   place p={p} D0={D0}: lc_T(C)=0, C has residue degree 17, gcd(C, C_{X}) = 1 '
                        f'-> no affine critical point [X at the place, P lifting]')
                    found += 1
                    break
                continue
            if Cb.degree() != 18:
                continue
            G = Cb.gcd(Xb)
            if G.degree() != 1:
                continue
            T0 = lin_root(G, p)
            ok, info = residue_scales_and_test(F, D0, T0, f'crit {X} deg {h.degree()}')
            if ok:
                say(f'   place p={p} D0={D0}: C full degree 18, unique residue node T0={T0}; {info}')
                found += 1
                break
        if found >= want:
            return found
    return found


def exact_small(g, X):
    """Base factor g of degree <= 2: gcd_T(C, C_X) over Q[D]/(g), strip guard nodes."""
    K = NF(g)
    Dx = K.red(x)
    A = C_over_K(K, Dx, None)
    Bp = dict_over_K(K, deriv_dict(Cd, X), Dx)
    G = K.gcd(A, Bp)
    deg0 = len(G) - 1
    stripped = []
    for name, r in (('T', flint.fmpq_poly(0)), ('T-1', flint.fmpq_poly(1)), ('T-D', Dx)):
        while len(G) > 1 and K.ev(G, r).is_zero():
            G = K.divlin(G, r)
            stripped.append(name)
    rest = len(G) - 1
    extra = []
    if rest > 0:
        r = K.red(1 - x)
        while len(G) > 1 and K.ev(G, r).is_zero():
            G = K.divlin(G, r)
            extra.append('T+D-1')
        rest = len(G) - 1
    return deg0, stripped, extra, rest


def run_critical():
    facs = {'D': [], 'T': []}
    for line in open(f'{W}/data/crit_factors.txt'):
        X, e, *co = line.split()
        facs[X].append((int(e), flint.fmpz_poly([int(v) for v in co])))
    lc = flint.fmpz_poly([0])
    lcd = {}
    for (i, j), v in Cd.items():
        if j == 18:
            lcd[i] = v
    lc = flint.fmpz_poly([lcd.get(i, 0) for i in range(max(lcd) + 1)])
    for X in ('D', 'T'):
        for e, h in facs[X]:
            n = h.degree()
            if n <= 2:
                deg0, stripped, extra, rest = exact_small(h, X)
                verdict = 'every common node violates a guard' if rest == 0 and not extra else \
                    ('every guarded common node lies on D+T=1' if rest == 0 else 'NOT EXCLUDED')
                say(f'[X] R_{X} factor {h} (mult {e}): gcd_T(C, C_{X}) over Q[D]/(g) has degree {deg0}; '
                    f'guard roots removed {stripped}; on D+T=1: {extra}; remaining degree {rest}: {verdict}')
                if verdict == 'NOT EXCLUDED':
                    FAILS.append(('small', X, str(h)))
            else:
                isl = lc.gcd(h).degree() == h.degree()
                say(f'R_{X} factor of degree {n} (mult {e}){" = lc_T(C) up to a constant" if isl else ""}:')
                got = place_critical(h, X, want=2, lcfactor=isl)
                if got == 0:
                    FAILS.append(('large', X, n))
                    say('   !! no suitable place found')


# ---------------------------------------------------------------- sections
SECTIONS = [  # name, D(x), T(x), guard values of x (D in {0,1}, T in {0,1}, D = T)
    ('D = 2', flint.fmpq_poly([2]), x),
    ('D + T = 0', x, -x),
    ('T = 2D', x, 2 * x),
    ('D = 2T', 2 * x, x),
    ('D + T = 1', x, 1 - x),
]


def run_sections():
    for name, Dx, Tx in SECTIONS:
        g = flint.fmpq_poly(0)
        for (i, j), v in Cd.items():
            g += v * Dx ** i * Tx ** j
        assert not g.is_zero()
        num = g.numer()
        const, fl = num.factor()
        guards = [Dx, Dx - 1, Tx, Tx - 1, Dx - Tx]
        say(f'section {name}: C restricted has degree {g.degree()}; factors {[(h.degree(), e) for h, e in fl]}')
        for h, e in fl:
            hq = flint.fmpq_poly(h)
            isguard = False
            if h.degree() == 1:
                r = -flint.fmpq(int(h.coeffs()[0]), int(h.coeffs()[1]))
                isguard = any(gg(r) == 0 for gg in guards)
            if isguard:
                say(f'   factor {h} ^{e}: on a guard (D, T in {{0,1}} or D = T)')
                continue
            if h.degree() <= 2:
                K = NF(hq)
                xx = K.red(x)
                Dk, Tk = K.red(Dx), K.red(Tx)
                Ps, Qs = scale_over_K(K, Pd, Dk, Tk), scale_over_K(K, Qd, Dk, Tk)
                kp = kq = 0
                while Ps and Ps[0].is_zero():
                    Ps = Ps[1:]
                    kp += 1
                while Qs and Qs[0].is_zero():
                    Qs = Qs[1:]
                    kq += 1
                G = K.gcd(Ps, Qs)
                say(f'   [X] factor {h} ^{e}: over Q[x]/(h) P = c^{kp} P1, Q = c^{kq} Q1 with deg P1 = {len(Ps) - 1}, '
                    f'deg Q1 = {len(Qs) - 1}; gcd(P1, Q1) has degree {len(G) - 1}'
                    f'{" -> no nonzero common scale (excluded since c != 0)" if len(G) == 1 else " !! NOT EXCLUDED"}')
                if len(G) != 1:
                    FAILS.append(('section small', name, str(h)))
                continue
            found = 0
            for p in PRIMES:
                F = Field(p)
                for x0 in simple_roots(h, p):
                    D0, T0 = evq(Dx, x0, p), evq(Tx, x0, p)
                    ok, info = residue_scales_and_test(F, D0, T0, f'section {name}')
                    if ok:
                        say(f'   factor of degree {h.degree()} ^{e}: place p={p} x0={x0} (D0={D0}, T0={T0}); {info}')
                        found += 1
                        break
                if found >= 2:
                    break
            if found == 0:
                FAILS.append(('section', name, h.degree()))
                say('   !! no suitable place found')


# ---------------------------------------------------------------- controls
def run_controls():
    co = [int(l) for l in open(f'{W}/data/ia-eliminant.txt') if l.strip()]
    Fel = flint.fmpz_poly(co)
    say(f'round-5 eliminant F (ChatGPT data file, used only as a control): degree {Fel.degree()}')
    npos = 0
    for p in PRIMES[:6]:
        F = Field(p)
        for D0 in simple_roots(Fel, p)[:3]:
            Cb = poly_in_T(Cd, D0, p)
            hits = []
            for T0, e in Cb.roots():
                T0 = int(T0)
                Pb, Qb = scale_poly(Pd, D0, T0, p), scale_poly(Qd, D0, T0, p)
                G = Pb.gcd(Qb)
                for h, ee in G.factor()[1]:
                    if h.degree() != 1:
                        continue
                    c0 = lin_root(h, p)
                    r = trace_test(F, par, D0, T0, c0)
                    assert r['E_zero'] and r['moments_ok']
                    if r['rank4'] == 4 and r.get('detH') and r.get('tau') == 0 and r.get('membership_residue_zero'):
                        hits.append((T0, c0))
            say(f'   p={p} D0={D0}: points of C over F_p above D0 with tau = 0 (membership holding): {hits}')
            npos += len(hits) == 1
    say(f'positive control: exactly one tau-zero point above {npos} sampled roots of F')
    # negative control: random points of C
    rng = random.Random(7)
    p = PRIMES[0]
    F = Field(p)
    tot = zero = memfail = 0
    while tot < 200:
        D0 = rng.randrange(2, p)
        Cb = poly_in_T(Cd, D0, p)
        for T0, e in Cb.roots():
            T0 = int(T0)
            G = scale_poly(Pd, D0, T0, p).gcd(scale_poly(Qd, D0, T0, p))
            if G.degree() != 1:
                continue
            c0 = lin_root(G, p)
            r = trace_test(F, par, D0, T0, c0)
            assert r['E_zero'] and r['moments_ok']
            if r['rank4'] != 4 or not r.get('detH'):
                continue
            tot += 1
            zero += r.get('tau') == 0
            memfail += not r.get('membership_residue_zero')
    say(f'negative control: {tot} random points of C over F_{p}: source identity holds at all, '
        f'tau = 0 at {zero}, membership fails at {memfail}')


t0 = time.time()
{'critical': run_critical, 'sections': run_sections, 'controls': run_controls}[MODE]()
say(f'failures: {FAILS}')
say('RESULT:', 'ALL EXCLUDED' if not FAILS else 'PROBLEMS')
say('time %.1fs' % (time.time() - t0))
