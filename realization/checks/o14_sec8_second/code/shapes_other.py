"""The other rows of tab:shapes (not part of the review finding, recomputed so that the orbit list is
built from own factors): m = 1 shape tests, common-root test and two-root elimination (F4);
m = 2 shape tests and two-root elimination with (t-1) fbar'.  The m = 2 factors of lem:v2f4 come
from v2f4.py.  Own code from the note's definitions (proof of prop:endpointcases).

Shape tests on H with H(0) = 0 (after removing the known power of t):
  dbl(H):  H/t^v has a nonzero double root           -> discriminant
  half(H): H has two nonzero roots xi, xi/2          -> Res_xi(H(xi)/xi^v, H(xi/2)/xi^v)
Two-root elimination with U_5(9) = span{fbar, v}:
  fbar(xi/2) v(xi) - fbar(xi) v(xi/2) = 0,  N_7(fbar) = N_7(v) = 0 (opening II):
  Res_zeta(E_fbar, E_v) -> R(xi), then Res_xi(W1, R).
"""
import sys, json, time
import sympy as sp
from common import fbar
from flintutil import to_fl, strip, CTX, GENS, b, x, z

t = sp.Symbol('t')
T0 = time.time()
def log(*a):
    print(*a, flush=True)
Gb, Gx, Gz = GENS['b'], GENS['x'], GENS['z']
RESULTS = {}

def val(H):
    P = sp.Poly(sp.expand(H), t)
    return min(m[0] for m in P.monoms())

def report(P, label, m):
    bad = [Gb - 9, Gb - 10, Gb - 11, Gb - 12] if m == 1 else [Gb - 10, Gb - 11, Gb - 12]
    c, fac = P.factor()
    RESULTS['m%d %s' % (m, label)] = [(str(g), int(e)) for g, e in fac]
    out = sorted((g.degrees()[0], e, str(g) if g.degrees()[0] <= 3 else 'deg %d' % g.degrees()[0],
                  ' (fbar_5 = 0)' if any(g == q for q in bad) else '') for g, e in fac)
    log('RESULT %s:' % label, out)
    for g, e in fac:
        assert g.degrees()[1:] == (0, 0, 0, 0)

def dbl(H, label, m):
    v = val(H)
    Q = sp.Poly(sp.expand(sp.cancel(H / t ** v)), t)
    D = to_fl(sp.discriminant(Q.as_expr(), t).subs(b, b))
    report(D, 'dbl(%s)' % label, m)

def half(H, label, m):
    v = val(H)
    Q = sp.expand(sp.cancel(H / t ** v))
    A = to_fl(Q.subs(t, x)); B = to_fl(Q.subs(t, x / 2))
    report(A.resultant(B, 'x'), 'half(%s)' % label, m)

def E_poly(p):
    num = sp.expand(x ** 5 * p.subs(t, z) - z ** 3 * (6 * z ** 2 - 15 * z * x + 10 * x ** 2) * p.subs(t, x))
    E = sp.cancel(num / (z * x * (z - x)))
    assert sp.fraction(sp.together(E))[1].free_symbols == set()
    return sp.expand(E)

def tworoot(FB, v, label, m):
    W1 = sp.expand(FB.subs(t, x / 2) * v.subs(t, x) - FB.subs(t, x) * v.subs(t, x / 2))
    nz = [Gx, Gz, Gz - Gx]
    W1f = strip(to_fl(W1), nz, log, 'W1')
    Ef = strip(to_fl(E_poly(FB)), nz, log, 'E_fbar')
    Evf = strip(to_fl(E_poly(v)), nz, log, 'E_v')
    R = strip(Ef.resultant(Evf, 'z'), nz, log, 'Res_zeta')
    report(W1f.resultant(R, 'x'), 'tworoot(%s)' % label, m)

for m in (1, 2):
    fb = fbar(m, b)
    FB = sum(fb[i] * t ** i for i in range(1, 6))
    dF = sp.diff(FB, t)
    log('=== m = %d ===' % m)
    if m == 1:
        G = sp.expand(t * dF - FB)
        dbl(FB, 'fbar', m); half(FB, 'fbar', m)
        dbl(dF, "fbar'", m); half(dF, "fbar'", m)
        dbl(G, "t fbar' - fbar", m); half(G, "t fbar' - fbar", m)
        half(sp.diff(G, t), "(t fbar' - fbar)'", m)
        JF = sp.integrate(FB, (t, 0, t))
        A = to_fl(sp.cancel(FB / t).subs(t, x)); B = to_fl(sp.cancel(JF / t ** 2).subs(t, x))
        report(A.resultant(B, 'x'), 'common(fbar, J fbar)', m)
        tworoot(FB, sp.expand(t * dF), "t fbar'", m)
    else:
        dbl(FB, 'fbar', m); half(FB, 'fbar', m)
        dbl(dF, "fbar'", m); half(dF, "fbar'", m)
        tworoot(FB, sp.expand((t - 1) * dF), "(t-1) fbar'", m)
json.dump(RESULTS, open('factors_other.json', 'w'), indent=1)
log('time %.1f s' % (time.time() - T0))
