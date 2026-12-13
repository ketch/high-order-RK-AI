"""Check C-b, step 5 (workstation, python-flint 0.9): the global scale c = U/V on the I-alpha source.

Rows: c^i P (i = 0..5) and c^i Q (i = 0..4), binary degree 11, an 11 x 12 matrix over Z[D, T]
(columns = coefficients of c^0..c^11). Signed maximal minors v_k = (-1)^k det(M without column k);
at a point where P, Q have exactly one common root c (and P keeps degree 6), v is proportional to
(1, c, ..., c^11), so c = v_1/v_0 =: U/V with V != 0. Exact determinants by fraction-free (Bareiss)
elimination in Z[D, T]. Checks: common content of U, V and its support; bidegrees after removal;
C divides the numerators of P(U/V) and Q(U/V) exactly; V is not divisible by C; residue controls.
Also: Res_T(P, Q) in Z[D, c] and its factor involving both D and c.
"""
import sys
import time
import random
import flint
from opp import load_source, scale_poly, poly_in_T

W = sys.argv[1]
ctx3 = flint.fmpz_mpoly_ctx.get(('c', 'D', 'T'), 'lex')
ctx2 = flint.fmpz_mpoly_ctx.get(('D', 'T'), 'lex')
Pd, Qd, Cd, par = load_source(W)


def say(*a):
    print(*a, flush=True)


def coeffs_c(dct):
    deg = max(i for (i, j, k) in dct)
    out = [dict() for _ in range(deg + 1)]
    for (i, j, k), v in dct.items():
        out[i][(j, k)] = v
    return [ctx2.from_dict(d) if d else ctx2.from_dict({}) for d in out]


def bareiss_det(M):
    M = [row[:] for row in M]
    n = len(M)
    sign = 1
    prev = ctx2.from_dict({(0, 0): 1})
    for k in range(n - 1):
        if M[k][k].is_zero():
            sw = next((r for r in range(k + 1, n) if not M[r][k].is_zero()), None)
            if sw is None:
                return ctx2.from_dict({})
            M[k], M[sw] = M[sw], M[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) / prev   # exact (raises otherwise)
        prev = M[k][k]
    return sign * M[n - 1][n - 1]


t0 = time.time()
pc, qc = coeffs_c(Pd), coeffs_c(Qd)
assert len(pc) == 7 and len(qc) == 8
zero = ctx2.from_dict({})
rows = []
for i in range(6):
    rows.append([zero] * i + pc + [zero] * (5 - i))
for i in range(5):
    rows.append([zero] * i + qc + [zero] * (4 - i))
assert all(len(r) == 12 for r in rows) and len(rows) == 11
minor = lambda k: bareiss_det([r[:k] + r[k + 1:] for r in rows])
V = minor(0)
U = -minor(1)
say(f'raw V: degrees {V.degrees()}, raw U: degrees {U.degrees()}  ({time.time() - t0:.1f}s)')
G = V.gcd(U)
cst, fl = G.factor()
say('common content of U, V:', cst, [(str(g), e) for g, e in fl])
D, T = ctx2.gens()
guards = [D, T, D - 1, T - 1]
support_ok = all(any(g == h or g == -h for h in guards) for g, e in fl)
say('content supported on D T (D-1) (T-1) = 0:', support_ok)
U, V = U / G, V / G
say(f'U, V after content removal: bidegrees {U.degrees()} and {V.degrees()}')
C = ctx2.from_dict(Cd)
# exact divisibility checks
for name, co in (('P', pc), ('Q', qc)):
    n = len(co) - 1
    X = zero
    Upow = [ctx2.from_dict({(0, 0): 1})]
    Vpow = [ctx2.from_dict({(0, 0): 1})]
    for k in range(n):
        Upow.append(Upow[-1] * U)
        Vpow.append(Vpow[-1] * V)
    for k in range(n + 1):
        X += co[k] * Upow[k] * Vpow[n - k]
    try:
        _ = X / C
        exact = True
    except Exception:
        exact = False
    say(f'V^{n} {name}(U/V): bidegree {X.degrees()}; exactly divisible by C: {exact}  ({time.time() - t0:.1f}s)')
try:
    _ = V / C
    say('V divisible by C: True  (!!)')
except Exception:
    say('V divisible by C: False')
# residue controls: random points of C mod p, unique common scale equals U/V
p = 100003
rng = random.Random(11)
tot = agree = 0
Ud, Vd = U.to_dict(), V.to_dict()
ev = lambda d, a, b: sum(int(v) * pow(a, i, p) * pow(b, j, p) for (i, j), v in d.items()) % p
while tot < 100:
    D0 = rng.randrange(2, p)
    for T0, e in poly_in_T(Cd, D0, p).roots():
        T0 = int(T0)
        Gs = scale_poly(Pd, D0, T0, p).gcd(scale_poly(Qd, D0, T0, p))
        if Gs.degree() != 1:
            continue
        cof = Gs.coeffs()
        c0 = (-int(cof[0])) * pow(int(cof[1]), -1, p) % p
        v0 = ev(Vd, D0, T0)
        tot += 1
        agree += v0 != 0 and (ev(Ud, D0, T0) - c0 * v0) % p == 0
say(f'residue control at p = {p}: U/V equals the common scale at {agree} of {tot} random points of C')
# elimination of T from the scale rows: factor involving both D and c
Pm, Qm = ctx3.from_dict(Pd), ctx3.from_dict(Qd)
R = Pm.resultant(Qm, 'T')
cst, fl = R.factor()
both = [(g.degrees(), e) for g, e in fl if g.degrees()[0] > 0 and g.degrees()[1] > 0]
say('Res_T(P, Q) factors involving both c and D: degrees (c, D, T) and multiplicity:', both)
say('other factors:', [(str(g), e) for g, e in fl if not (g.degrees()[0] > 0 and g.degrees()[1] > 0)])
say('time %.1fs' % (time.time() - t0))
