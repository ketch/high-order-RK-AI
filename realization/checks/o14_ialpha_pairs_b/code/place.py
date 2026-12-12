# Checker B, item 2: the admissible I-alpha source point at degree-one places of F, and on all Galois orbits of F
# modulo a prime (in the algebra F_p[D]/(F)), with the opening tests of openings.py.
#
# usage: python3 place.py ELIMINANT CURVE CERT.gz p mode
#   mode "scan"  : report lc, squarefreeness and the simple F_p-roots of F
#   mode "place:D0" : degree-one place D = D0. T is found independently: all F_p-roots of Res_c(P,Q)(D0,T)
#                  (P, Q from data/source_eqs.json, own derivation), each tested; t* of the round-5 certificate
#                  and the curve C are used only as cross-checks.
#   mode "algebra": all orbits at once in A = F_p[D]/(F); T = t*(D) from the certificate (a candidate only: the
#                  source equations, the scale, the identity and tau = 0 are verified in A).
import sys, gzip, time
import numpy as np
from fractions import Fraction
from ring import PF, AF, NonUnit, poly_gcd_np, trim
from pipeline import Ctx

def load_F(path):
    return [int(l) for l in open(path) if l.strip()]

def load_curve(path):
    C = {}
    for l in open(path):
        if l.strip():
            i, j, cf = l.split()
            C[(int(i), int(j))] = int(cf)
    return C

def curve_coeffT(C, j):
    deg = max(i for (i, jj) in C if jj == j)
    return [C.get((i, j), 0) for i in range(deg + 1)]

def load_U(path, js):
    out = {}
    with gzip.open(path, "rt") as fh:
        for ln, line in enumerate(fh, start=1):
            j = ln - 2
            if j in js:
                out[j] = [int(x) for x in line.split()]
            if ln - 2 >= max(js):
                break
    return out

def eval_all(coeffs, p):
    """values of an integer polynomial at every point of F_p (numpy Horner)"""
    xs = np.arange(p, dtype=np.int64)
    acc = np.zeros(p, dtype=np.int64)
    for a in reversed(coeffs):
        acc = (acc * xs + (a % p)) % p
    return acc

def polyval_mod(coeffs, x, p):
    acc = 0
    for a in reversed(coeffs):
        acc = (acc * x + a) % p
    return acc

def scan(Fc, p):
    lc = Fc[-1] % p
    Fm = np.array([a % p for a in Fc], dtype=np.int64)
    dF = np.array([(i * Fc[i]) % p for i in range(1, len(Fc))], dtype=np.int64)
    g = poly_gcd_np(Fm, dF, p)
    vals = eval_all(Fc, p)
    roots = [int(r) for r in np.nonzero(vals == 0)[0]]
    simple = [r for r in roots if polyval_mod([(i * Fc[i]) for i in range(1, len(Fc))], r, p) != 0]
    return lc != 0, len(g) - 1, roots, simple

def det_mod(M, p):
    M = [r[:] for r in M]
    n = len(M); det = 1
    for col in range(n):
        pr = next((i for i in range(col, n) if M[i][col] % p), None)
        if pr is None:
            return 0
        if pr != col:
            M[col], M[pr] = M[pr], M[col]; det = -det
        det = det * M[col][col] % p
        iv = pow(M[col][col], p - 2, p)
        for i in range(col + 1, n):
            if M[i][col] % p:
                f = M[i][col] * iv % p
                M[i] = [(a - f * b) % p for a, b in zip(M[i], M[col])]
    return det % p

def sylvester_res(P, Q, p):
    """resultant with formal degrees len-1"""
    m, n = len(P) - 1, len(Q) - 1
    N = m + n
    rows = []
    for i in range(n):
        r = [0] * N
        for k, a in enumerate(reversed(P)):
            r[i + k] = a % p
        rows.append(r)
    for i in range(m):
        r = [0] * N
        for k, a in enumerate(reversed(Q)):
            r[i + k] = a % p
        rows.append(r)
    return det_mod(rows, p)

def evPQ(co, D0, T0, p):
    s = 0
    for a, b, cf in co:
        s = (s + int(cf) * pow(D0, a, p) * pow(T0, b, p)) % p
    return s

def interp(xs, ys, p):
    """Lagrange interpolation mod p, ascending coefficients"""
    n = len(xs)
    coeffs = [0] * n
    for i in range(n):
        # basis polynomial
        num = [1]; den = 1
        for j in range(n):
            if j != i:
                num = [((num[k - 1] if k > 0 else 0) - xs[j] * (num[k] if k < len(num) else 0)) % p for k in range(len(num) + 1)]
                den = den * (xs[i] - xs[j]) % p
        f = ys[i] * pow(den, p - 2, p) % p
        for k in range(n):
            coeffs[k] = (coeffs[k] + f * num[k]) % p
    return coeffs

def fmt(x):
    return x.rep() if hasattr(x, "rep") else str(x)

def report(res, log):
    a = res["assign"]
    log("  tau = 0; t = %s; w = b/t = %s; Y = %s" % (fmt(res["t"]), fmt(res["w"]), fmt(res["Y"])))
    for name in ("w", "Y"):
        o = a[name]
        op = o["opening"]
        log(f"  simple node {name}: joint 12 moments {'pass' if o['joint_ok'] else 'FAIL'}; local D_lam g + s'g on double "
            f"eigenline {o['local_ok']}; opposite scalar identity {'pass' if o['scalar_ok'] else 'fail'}")
        log(f"    I-alpha: {op['Ia'][0]} of {op['Ia'][2]} relations nonzero (units), {op['Ia'][1]} zero; Hankel minors {op['Ia_hankel']}")
        log(f"    I-beta : {op['Ib'][0]} of {op['Ib'][2]} relations nonzero (units), {op['Ib'][1]} zero")
        log(f"    II-alpha: {op['IIa'][0]} of {op['IIa'][2]} relations nonzero (units), {op['IIa'][1]} zero; Hankel det {op['IIa_hankel']}")
        log(f"    moments m1..m6 = {[fmt(x) for x in o['m']] if hasattr(o['m'][0], 'v') and isinstance(o['m'][0].v, int) else '(algebra elements)'}")
    s = res["self"]
    log(f"  self-control (source functional B(Jf,.)): I-alpha {s['Ia']} Hankel {s['Ia_hankel']}; I-beta {s['Ib']}; II-alpha {s['IIa']}")

def main():
    Fpath, Cpath, Upath, p, mode = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
    log = print
    Fc = load_F(Fpath)
    log(f"F: degree {len(Fc) - 1}; prime p = {p}")
    if mode == "scan":
        ok, gdeg, roots, simple = scan(Fc, p)
        log(f"lc(F) unit: {ok}; deg gcd(F, F') mod p = {gdeg}; F_p-roots {roots}; simple {simple}")
        return
    C = load_curve(Cpath)
    U = load_U(Upath, {16, 17})
    C17, C18 = curve_coeffT(C, 17), curve_coeffT(C, 18)
    if mode.startswith("place:"):
        D0 = int(mode.split(":")[1])
        assert polyval_mod(Fc, D0, p) == 0
        dF = polyval_mod([(i * Fc[i]) for i in range(1, len(Fc))], D0, p)
        log(f"[M] F(D0) = 0 at D0 = {D0}; F'(D0) = {dF} (nonzero: simple root); lc(F) mod p = {Fc[-1] % p}")
        assert dF != 0 and Fc[-1] % p != 0
        R = PF(p)
        ctx = Ctx(R)
        # Res_c(P,Q)(D0, T): degree in T <= 7*3 + 6*3 = 39; interpolate from 40 points, check 10 more
        degb = 7 * max(b for co in ctx.Pc for a, b, cf in co) + 6 * max(b for co in ctx.Qc for a, b, cf in co)
        xs = list(range(2, 2 + degb + 1 + 10))
        ys = []
        for T0 in xs:
            P = [evPQ(co, D0, T0, p) for co in ctx.Pc]
            Q = [evPQ(co, D0, T0, p) for co in ctx.Qc]
            ys.append(sylvester_res(P, Q, p))
        Rs = interp(xs[:degb + 1], ys[:degb + 1], p)
        assert all(polyval_mod(Rs, x, p) == y for x, y in zip(xs[degb + 1:], ys[degb + 1:])), "interpolation check failed"
        while Rs and Rs[-1] == 0:
            Rs.pop()
        log(f"[M] Res_c(P,Q)(D0,T): degree {len(Rs) - 1} in T (bound {degb}); 10 extra evaluation points agree")
        # cross-check: C(D0,T) divides Res
        CT = [sum(cf * pow(D0, i, p) for (i, j), cf in C.items() if j == jj) % p for jj in range(19)]
        rem = poly_rem_list(Rs, CT, p)
        log(f"[M] cross-check: C(D0,T) (check B's curve) divides Res(D0,T): {all(r == 0 for r in rem)}")
        vals = eval_all(Rs, p)
        Troots = [int(r) for r in np.nonzero(vals == 0)[0]]
        log(f"[M] F_p-roots T of Res(D0,T): {len(Troots)}")
        found = []
        for T0 in Troots:
            Tel = R.c(T0)
            try:
                res = ctx.full(R.c(D0), Tel)
            except NonUnit as e:
                log(f"  T = {T0}: excluded by a guard or non-unit ({e})")
                continue
            except AssertionError as e:
                log(f"  T = {T0}: assertion: {e}")
                continue
            info = res["src"]["info"]
            log(f"  T = {T0}: source point: c = {res['src']['c'].v}, gcd(P,Q) degree {info['gcd_deg']}, P lead unit {info['P_lead_unit']}, "
                f"P const unit {info['P_const_unit']}; s = {res['src']['s'].v}, beta = {res['src']['beta'].v}; tau = {res['tau'].v}")
            if res["tau_zero"]:
                found.append(T0)
                report(res, log)
        log(f"[M] F_p-points above D0 that pass the source equations and have tau = 0: {found}")
        # cross-check with t* of the certificate
        c17, c18 = polyval_mod(C17, D0, p), polyval_mod(C18, D0, p)
        u16, u17 = polyval_mod(U[16], D0, p), polyval_mod(U[17], D0, p)
        tstar = (c18 * u16 - c17 * u17) * pow(c18 * u17 % p, p - 2, p) % p
        log(f"[M] cross-check: t*(D0) from the round-5 certificate = {tstar} (C18 U17 = {c18 * u17 % p})")
    elif mode == "algebra":
        t0 = time.time()
        ok, gdeg, roots, simple = scan(Fc, p)
        assert ok and gdeg == 0, "F not squarefree of full degree mod p"
        R = AF(p, Fc)
        Dg = R.gen()
        ctx = Ctx(R)
        c17, c18 = R.from_poly(C17), R.from_poly(C18)
        u16, u17 = R.from_poly(U[16]), R.from_poly(U[17])
        den = c18 * u17
        log(f"[M] A = F_p[D]/(F): F squarefree mod p, full degree; C18*U17 is {den.rep()}")
        T = (c18 * u16 - c17 * u17) / den
        res = ctx.full(Dg, T)
        info = res["src"]["info"]
        log(f"[M] source in A: guards D, T, D-1, T-1, D-T, d units; gcd(P,Q) linear; P leading coefficient unit {info['P_lead_unit']}; "
            f"identity (D_y+1)(D_z f + s f) = beta f holds; four-row rank 4 with unit pivots; plane membership of S; "
            f"tau = 0 in A: {res['tau_zero']}")
        assert res["tau_zero"]
        report(res, log)
        log(f"time {time.time() - t0:.1f} s")
    else:
        raise SystemExit("unknown mode")

def poly_rem_list(a, b, p):
    a = list(a); b = list(b)
    while b and b[-1] == 0:
        b.pop()
    ib = pow(b[-1], p - 2, p)
    while len(a) >= len(b):
        q = a[-1] * ib % p
        sh = len(a) - len(b)
        for i in range(len(b)):
            a[sh + i] = (a[sh + i] - q * b[i]) % p
        a.pop()
        while a and a[-1] == 0:
            a.pop()
    return a

if __name__ == "__main__":
    main()
