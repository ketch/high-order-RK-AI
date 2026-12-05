"""peN: input polynomials and Bezout certificates of the new Step 5 of thm:A (geometric family).

proof.tex, Step 5 "The geometric family" and appendix "Resultant identities" (route adopted
2026-12-05). The arrays are defined in `peN_common.py` (docstring there). This script
* checks that Q1a, R2U*, R3U*, R2Th, R3Th agree with `RKBound/P2/ThmA/GeoInput.lean` (unchanged
  from the previous route),
* computes the Bezout certificates U*A + V*B = D (Sylvester adjugate, common nu-content removed)
  for (Q1a, GamA), (R2Th, R2Dl), (R3Th, R3Dl) with `p2e_polyz.py`, checks them exactly, and factors
  Res_x and D (f, g*, P10 as in proof.tex, `p2e_common.py`),
* writes `peN_data.json`.
Usage: python3 peN_data.py > peN_data.log   (about 20 s)
"""
import sys, os, re, json, time
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from p2e_common import nu, x, f_pol, g_pol, P10_pol, split_harmless  # noqa
from p2e_polyz import from_sympy, to_sympy, padd, pmul, degx, degnu, stats, bezout_adjugate, \
    content_nu, divide_nu  # noqa
from peN_common import compute  # noqa

T0 = time.time()
LEAN = os.path.dirname(HERE)
n = nu


def stamp(msg):
    print(f"[{time.time()-T0:8.1f}s] {msg}", flush=True)


def lean_defs(path):
    out = {}
    txt = open(path).read()
    for m in re.finditer(r"^def (\w+) : P[123] := (\[[^\n]*(?:\n  [^\n]*)*)", txt, re.M):
        out[m.group(1)] = json.loads(m.group(2).replace("\n", " "))
    return out


def ev2(A):
    return sp.expand(sum(sum(c*n**i for i, c in enumerate(col))*x**j for j, col in enumerate(A)))


NAMED = {"f": f_pol, "g*": g_pol, "P10": P10_pol}


def name_of(fc):
    for k, v in NAMED.items():
        if sp.expand(fc - v) == 0 or sp.expand(fc + v) == 0:
            return k
    return None


R = compute()
GI = lean_defs(os.path.join(LEAN, "RKBound/P2/ThmA/GeoInput.lean"))
for k in ("Q1a", "R2U0", "R2U1", "R2U2", "R2Th", "R3U0", "R3U1", "R3U2", "R3Th"):
    assert sp.expand(ev2(GI[k]) - R[k]) == 0, k
stamp("Q1a, R2U*, R3U*, R2Th, R3Th agree with GeoInput.lean")
for k in ("kQ", "kG", "kR2", "kR3"):
    print(f"  {k} = {sp.factor(R[k])}")
for k in ("Q1a", "GamA", "R2Th", "R2Dl", "R3Th", "R3Dl"):
    print(f"  {k}: deg_x {sp.degree(R[k], x)}, deg_n {sp.degree(R[k], n)}, "
          f"{len(sp.Poly(R[k], n, x).terms())} terms")


def describe(label, Rd):
    Rs = to_sympy(Rd, n, x)
    c0, lm, rest = split_harmless(Rs)
    print(f"  {label}: constant {c0}; (n+l)^k: {lm}; other factors:",
          [(name_of(fc) or str(fc)[:60], sp.degree(fc, n), mlt) for fc, mlt in rest], flush=True)
    for fc, mlt in rest:
        assert name_of(fc) is not None, f"unnamed factor {fc}"


def certify(label, A, B):
    stamp(f"{label}: deg_x A = {degx(A)}, deg_x B = {degx(B)}; A {stats(A)}; B {stats(B)}")
    bound = degx(B)*degnu(A) + degx(A)*degnu(B)
    U, V, Rr = bezout_adjugate(A, B, bound)
    stamp(f"{label}: adjugate certificate verified. U {stats(U)}; V {stats(V)}; R {stats(Rr)}")
    describe("R = Res_x(A,B)", Rr)
    g = content_nu(U, V, Rr)
    stamp(f"{label}: common nu-content g = {sp.factor(g.as_expr())}")
    U2, V2, D2 = divide_nu(U, g), divide_nu(V, g), divide_nu(Rr, g)
    assert padd(pmul(U2, A), pmul(V2, B)) == D2
    assert all(j == 0 for (_, j) in D2)
    stamp(f"{label}: reduced certificate verified. U' {stats(U2)}; V' {stats(V2)}; D {stats(D2)}")
    describe("D = R/g", D2)
    ser = lambda D: [[i, j, str(v)] for (i, j), v in sorted(D.items())]
    return dict(U=ser(U2), V=ser(V2), D=ser(D2))


OUT = {k: str(sp.factor(R[k])) for k in ("kQ", "kG", "kR2", "kR3")}
for k in ("GamA", "R2Dl", "R3Dl"):
    OUT[k] = [[i, j, str(v)] for (i, j), v in sorted(from_sympy(R[k], n, x).items())]
OUT["certR1"] = certify("(R1) Q1a, GamA", from_sympy(R["Q1a"], n, x), from_sympy(R["GamA"], n, x))
for row in ("R2", "R3"):
    OUT[f"cert{row}"] = certify(f"({row}) {row}Th, {row}Dl", from_sympy(R[f"{row}Th"], n, x),
                                from_sympy(R[f"{row}Dl"], n, x))
json.dump(OUT, open(os.path.join(HERE, "peN_data.json"), "w"))
stamp("done")
