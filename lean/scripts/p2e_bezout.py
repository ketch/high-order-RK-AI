"""Phase II part (e): Bezout/resultant certificates for thm:A Step 5 (geometric family).

For each pair (A, B) in ZZ[nu][x] computes the Sylvester-adjugate cofactors U, V and R = Res_x(A, B)
(U A + V B = R), then removes the common nu-content g of (U, V, R) to get the reduced certificate
U' A + V' B = D, D = R/g. Verifies all identities exactly, factors R and D, records sizes, and checks
that every non-harmless factor of D is nonzero at all natural numbers (finite check + shift with
coefficients of one sign). Rows (R2)/(R3): also the gcd of the two resultants with Bezout in QQ[nu].
Usage: python3 p2e_bezout.py [R1|R2|R3|R4|all]   (reads p2e_geom_data.json)
"""
import sys, os, time, json
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p2e_common import nu, x, f_pol, g_pol, P10_pol, e_pol, split_harmless, nonvanishing_natural
from p2e_polyz import *

HERE = os.path.dirname(os.path.abspath(__file__))
T0 = time.time()
DATA = json.load(open(os.path.join(HERE, "p2e_geom_data.json")))
which = sys.argv[1] if len(sys.argv) > 1 else "all"
OUT = {}
NAMED = {"f": f_pol, "g*": g_pol, "P10": P10_pol, "e": e_pol}


def name_of(fc):
    for k, v in NAMED.items():
        if sp.expand(fc - v) == 0 or sp.expand(fc + v) == 0:
            return k
    return None


def stamp(msg):
    print(f"[{time.time()-T0:8.1f}s] {msg}", flush=True)


def describe(label, R):
    Rs = to_sympy(R, nu, x)
    c, lm, rest = split_harmless(Rs)
    print(f"  {label}: constant {c}; (nu+l)^k: {lm}; other factors:",
          [(name_of(fc) or str(fc)[:60], sp.degree(fc, nu), mlt) for fc, mlt in rest], flush=True)
    for fc, mlt in rest:
        N0, vals, cf = nonvanishing_natural(fc)
        print(f"    factor {name_of(fc) or str(fc)[:40]}: nonzero at naturals: N0={N0}, "
              f"values at 0..N0-1 {vals[:12]}{'...' if len(vals) > 12 else ''}, "
              f"shifted coefficient signs {'+' if cf[0] > 0 else '-'} (deg {len(cf)-1})", flush=True)
    return c, lm, rest


def certify(label, A, B):
    stamp(f"{label}: deg_x A = {degx(A)}, deg_x B = {degx(B)}; A {stats(A)}; B {stats(B)}")
    bound = degx(B)*degnu(A) + degx(A)*degnu(B)
    U, V, R = bezout_adjugate(A, B, bound)
    stamp(f"{label}: adjugate certificate verified. U {stats(U)}; V {stats(V)}; R {stats(R)}")
    describe("R = Res_x(A,B)", R)
    g = content_nu(U, V, R)
    stamp(f"{label}: common nu-content g = {sp.factor(g.as_expr())}")
    U2, V2, D2 = divide_nu(U, g), divide_nu(V, g), divide_nu(R, g)
    assert padd(pmul(U2, A), pmul(V2, B)) == D2
    stamp(f"{label}: reduced certificate verified. U' {stats(U2)}; V' {stats(V2)}; D {stats(D2)}")
    describe("D = R/g", D2)
    return dict(U=U2, V=V2, D=D2, Ufull=U, Vfull=V, R=R)


def ser(D):
    return [[i, j, str(c)] for (i, j), c in sorted(D.items())]


def P(s):
    return from_sympy(sp.sympify(s, locals={"nu": nu, "x": x}), nu, x)


if which in ("R1", "all"):
    Q1, Q2 = P(DATA["Q1"]), P(DATA["Q2"])
    cert = certify("(R1) Q1, Q2", Q1, Q2)
    OUT["R1"] = {k: ser(v) for k, v in cert.items()}
if which == "R1prem":
    Q1, Q2 = P(DATA["Q1"]), P(DATA["Q2"])
    # Alternative: reduce Q2 modulo Q1 first (pseudo-remainder), then Bezout of degrees 6 and 5.
    import sympy as sp2
    Q1s, Q2s = to_sympy(Q1, nu, x), to_sympy(Q2, nu, x)
    prem = sp.prem(sp.Poly(Q2s, x), sp.Poly(Q1s, x))
    pq = sp.pquo(sp.Poly(Q2s, x), sp.Poly(Q1s, x))
    lc = sp.Poly(Q1s, x).LC()
    print("  lc_x(Q1) =", sp.factor(lc))
    Rem = from_sympy(prem.as_expr(), nu, x)
    cR = sp.Poly(prem.as_expr(), x).content() if False else None
    print("  prem(Q2, Q1):", stats(Rem))
    T = from_sympy(pq.as_expr(), nu, x)
    print("  pseudo-quotient T:", stats(T))
    cert2 = certify("(R1') Q1, prem(Q2,Q1)", Q1, Rem)
    OUT["R1prem"] = dict(T=ser(T), Rem=ser(Rem), **{k: ser(v) for k, v in cert2.items()})

if which in ("R4", "all"):
    psi1 = to_sympy(P(DATA["R4"]["psi1"]), nu, x)
    cub = sp.factor_list(psi1)[1][-1][0]
    A = from_sympy(cub, nu, x)
    B = from_sympy(sp.expand(-sp.sympify(DATA["R4"]["G3N"], locals={"nu": nu, "x": x})), nu, x)
    print("(R4) cubic:", cub, "; quadratic:", to_sympy(B, nu, x))
    cert = certify("(R4) P_{nu+1}(x), <(t-1)h>_{nu+3}", A, B)
    OUT["R4"] = {k: ser(v) for k, v in cert.items()}

for row in ("R2", "R3"):
    if which not in (row, "all"):
        continue
    d = DATA[row]
    Th, Vp, Vf = P(d["Thj"]), P(d["Vpsi"]), P(d["Vphi"])
    c1 = certify(f"({row}) Theta_j, psi(Y)", Th, Vp)
    try:
        c2 = certify(f"({row}) Theta_j, Phi(x,Y)", Th, Vf)
    except ZeroDivisionError as err:
        gth = sp.gcd(to_sympy(Th, nu, x), to_sympy(Vf, nu, x))
        print(f"  ({row}) Res_x(Theta_j, Phi(x,Y)) is identically zero: gcd = {sp.factor(gth)}"
              f" (Theta_j divides Phi(x,Y): {sp.expand(gth - to_sympy(Th, nu, x)) == 0 or sp.expand(gth + to_sympy(Th, nu, x)) == 0})")
        OUT[row] = dict(psi={k: ser(v) for k, v in c1.items()}, phi="identically zero resultant")
        continue
    # gcd of the two resultants in QQ[nu] and Bezout combination
    R1s = sp.Poly(to_sympy(c1["D"], nu, x), nu); R2s = sp.Poly(to_sympy(c2["D"], nu, x), nu)
    s_, t_, G = sp.gcdex(R1s.to_field(), R2s.to_field())
    den = sp.lcm_list([sp.denom(c) for c in s_.all_coeffs() + t_.all_coeffs() + G.all_coeffs()])
    s_i, t_i, G_i = (s_*den), (t_*den), (G*den)
    assert (s_i*R1s.to_field() + t_i*R2s.to_field() - G_i).is_zero
    Gz = G_i.as_expr()
    print(f"  ({row}) gcd of the reduced resultants:", sp.factor(Gz))
    describe(f"({row}) gcd", from_sympy(Gz, nu, x))
    print(f"  ({row}) gcd Bezout multipliers: deg {s_i.degree()}, {t_i.degree()}; max coefficient bits",
          max(abs(sp.Rational(c).p).bit_length() for c in s_i.all_coeffs() + t_i.all_coeffs()))
    OUT[row] = dict(psi={k: ser(v) for k, v in c1.items()}, phi={k: ser(v) for k, v in c2.items()},
                    gcd=str(Gz), s=str(s_i.as_expr()), t=str(t_i.as_expr()))

json.dump(OUT, open(os.path.join(HERE, f"p2e_bezout_{which}.json"), "w"))
stamp("done")
