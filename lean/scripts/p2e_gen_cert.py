"""Generate the production certificate files of Phase II part (e), thm:A Step 5 / Appendix A.

  python3 lean/scripts/p2e_gen_cert.py R1  > lean/RKBound/P2/ThmA/GeoCertR1.lean
  python3 lean/scripts/p2e_gen_cert.py R23 > lean/RKBound/P2/ThmA/GeoCertR23.lean

Adapted from `chain()` in `p2e_emit.py` (prototype `p2e_proto_R1_chain.lean`). Specification: the
docstring of `RKBound/P2/ThmA/GeoElim.lean`.

Inputs (this directory):
* mode R1: `p2e_geom_data.json` (keys Uy, Vy, Q2, cQ2) and `p2e_bezout_R1.json` (key R1, fields U, V,
  D: the reduced cofactors);
* mode R23: `p2e_bezout_R2.json`, `p2e_bezout_R3.json` (key psi, fields U, V, D).
The input polynomials Q1a, Gya, Pya, R2Th, R2Vpsi, R3Th, R3Vpsi are read from
`RKBound/P2/ThmA/GeoInput.lean` (they are referred to as `GeoIn.*`, not re-emitted).

Before writing anything, the script checks every identity exactly in Python (fail-fast): the
y-step Uy*Gy + Vy*Py = cQ2*Q2 and the x-steps U*A + V*B = D with the arrays of GeoInput.lean, that D is
free of x, and that D equals the emitted factor product c0 * prod (n+l)^k * f^a * g^b * P10^c, with
f, g, P10 the arrays fA, gA, P10A of `Cert/Exceptional.lean` (also compared with that file).
Sizes are printed to stderr; the Lean file goes to stdout.
"""
import sys, os, re, json
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
LEAN = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from p2e_common import nu, x, f_pol, g_pol, P10_pol, split_harmless  # noqa: E402

Y = sp.Symbol("y")


def log(*a):
    print(*a, file=sys.stderr, flush=True)


# ---------------- arrays read from Lean files ----------------

def lean_defs(path):
    """{name: python list} for the lines `def NAME : P1/P2/P3 := [...]` of a Lean file."""
    out = {}
    txt = open(path).read()
    for m in re.finditer(r"^def (\w+) : P[123] := (\[[^\n]*(?:\n  [^\n]*)*)", txt, re.M):
        out[m.group(1)] = json.loads(m.group(2).replace("\n", " "))
    return out


# ---------------- representations ----------------
# dict polynomials: keys (i_nu, j_x) or (i_nu, j_x, k_y)

def dict_of_P2(A):
    return {(i, j): c for j, col in enumerate(A) for i, c in enumerate(col) if c}


def dict_of_P3(A):
    return {(i, j, k): c for k, a in enumerate(A) for (i, j), c in dict_of_P2(a).items()}


def dict_of_json(L):
    D = {(int(i), int(j)): int(v) for i, j, v in L}
    return {k: v for k, v in D.items() if v}


def dict_of_sympy(e, gens):
    P = sp.Poly(sp.expand(e), *gens)
    return {k: int(v) for k, v in P.terms() if v}


def dadd(*As):
    C = {}
    for A in As:
        for k, v in A.items():
            C[k] = C.get(k, 0) + v
    return {k: v for k, v in C.items() if v}


def dmul(A, B):
    C = {}
    for ka, a in A.items():
        for kb, b in B.items():
            k = tuple(p + q for p, q in zip(ka, kb))
            C[k] = C.get(k, 0) + a*b
    return {k: v for k, v in C.items() if v}


def dneg(A):
    return {k: -v for k, v in A.items()}


def arr1(col):
    """{i: c} -> Lean P1 literal (low degree first)."""
    d = max(col.keys(), default=-1)
    return "[" + ", ".join(str(col.get(i, 0)) for i in range(d+1)) + "]"


def arr2(D):
    """{(i, j): c} -> Lean P2 literal (list over x of lists over nu)."""
    dx = max((j for (_, j) in D), default=-1)
    cols = [{} for _ in range(dx+1)]
    for (i, j), c in D.items():
        cols[j][i] = c
    return "[" + ", ".join(arr1(c) for c in cols) + "]"


def arr3(D):
    """{(i, j, k): c} -> Lean P3 literal (list over y of P2)."""
    dy = max((k for (_, _, k) in D), default=-1)
    parts = [{} for _ in range(dy+1)]
    for (i, j, k), c in D.items():
        parts[k][(i, j)] = c
    return "[" + ", ".join(arr2(p) for p in parts) + "]"


def size(D):
    return f"{len(D)} terms, <= {max((abs(c).bit_length() for c in D.values()), default=0)} bits"


# ---------------- D as a product of factors ----------------

EXC = lean_defs(os.path.join(LEAN, "RKBound/P2/Cert/Exceptional.lean"))
NAMED = (("fA", f_pol), ("gA", g_pol), ("P10A", P10_pol))
for _nm, _pol in NAMED:   # the arrays of Exceptional.lean are the polynomials of p2e_common
    assert EXC[_nm] == [int(c) for c in reversed(sp.Poly(_pol, nu).all_coeffs())], _nm


def factor_product(D, label):
    """D (dict, free of x) -> Lean P1 expression of its factor product, after checking it."""
    assert all(j == 0 for (_, j) in D), f"{label}: D depends on x"
    Dexpr = sp.Add(*[c*nu**i for (i, _), c in D.items()])
    c0, lm, rest = split_harmless(Dexpr)
    sign, mult = 1, {}
    for fc, k in rest:
        fc = sp.expand(fc)
        hits = [(nm, s) for nm, pol in NAMED for s in (1, -1) if sp.expand(fc - s*pol) == 0]
        assert len(hits) == 1, f"{label}: unexpected factor {fc}"
        nm, s = hits[0]
        mult[nm] = mult.get(nm, 0) + k
        sign *= s**k
    c0 = int(c0*sign)
    assert c0 != 0 and all(l >= 1 for l in lm)
    prod = c0*sp.prod([(nu + l)**k for l, k in lm.items()]) * \
        sp.prod([pol**mult.get(nm, 0) for nm, pol in NAMED])
    assert sp.expand(prod - Dexpr) == 0, f"{label}: factor product differs from D"
    terms = [f"[{c0}]"] + [f"(linA {l})" for l, k in lm.items() for _ in range(k)] + \
        [nm for nm, _ in NAMED for _ in range(mult.get(nm, 0))]
    e = terms[0]
    for tm in terms[1:]:
        e = f"(mul1 {e} {tm})"
    desc = f"{c0}" + "".join(f" (n+{l})" + (f"^{k}" if k > 1 else "") for l, k in lm.items()) + \
        "".join(f" {nm}" + (f"^{mult[nm]}" if mult[nm] > 1 else "") for nm, _ in NAMED if nm in mult)
    log(f"  {label} = {desc}")
    return e, desc


HEADER = """import RKBound.P2.ThmA.GeoInput
import RKBound.P2.Cert.Exceptional

/-!
# Thm A Step 5, {title}: certificate data (generated)

Generated by `lean/scripts/p2e_gen_cert.py`; do not edit:

  `python3 lean/scripts/p2e_gen_cert.py {mode} > lean/RKBound/P2/ThmA/{file}`

{body}
The identities are checked here by `decide +kernel` on the array evaluator of `Cert/Arr.lean`; the
factor product of D is checked in the `isZero1` form. Used in `GeoElim.lean`.
-/

set_option maxHeartbeats 0
set_option maxRecDepth 1000000

namespace RK.ThmA.{ns}

open RK.Cert

"""


def gen_R1():
    GI = lean_defs(os.path.join(LEAN, "RKBound/P2/ThmA/GeoInput.lean"))
    G = json.load(open(os.path.join(HERE, "p2e_geom_data.json")))
    C = json.load(open(os.path.join(HERE, "p2e_bezout_R1.json")))["R1"]
    loc = {"nu": nu, "x": x, "y": Y}
    g3 = [nu, x, Y]
    Uy, Vy = (dict_of_sympy(sp.sympify(G[k], locals=loc), g3) for k in ("Uy", "Vy"))
    Q2 = dict_of_sympy(sp.sympify(G["Q2"], locals=loc), [nu, x])
    cQ2 = dict_of_sympy(sp.sympify(G["cQ2"], locals=loc), [nu, x])
    assert all(j == 0 for (_, j) in cQ2)
    Gy, Py, Q1 = dict_of_P3(GI["Gya"]), dict_of_P3(GI["Pya"]), dict_of_P2(GI["Q1a"])
    # the json inputs agree with GeoInput.lean
    for k, A in (("Gy", Gy), ("Py", Py)):
        assert dict_of_sympy(sp.sympify(G[k], locals=loc), g3) == A, k
    assert dict_of_sympy(sp.sympify(G["Q1"], locals=loc), [nu, x]) == Q1
    # y-step: Uy*Gy + Vy*Py = cQ2*Q2 (as polynomials in nu, x, y)
    rhs = {(i, j, 0): c for (i, j), c in dmul(cQ2, Q2).items()}
    assert dadd(dmul(Uy, Gy), dmul(Vy, Py), dneg(rhs)) == {}, "y-step identity fails"
    # x-step: U*Q1 + V*Q2 = D
    U, V, D = (dict_of_json(C[k]) for k in ("U", "V", "D"))
    assert dadd(dmul(U, Q1), dmul(V, Q2), dneg(D)) == {}, "x-step identity fails"
    fac, desc = factor_product(D, "D_R1")
    log(f"  Uy {size(Uy)}; Vy {size(Vy)}; Q2 {size(Q2)}; U' {size(U)}; V' {size(V)}; D {size(D)}")
    body = ("(R1): y-step `Uya·Gya + Vya·Pya = cQ2a·Q2a` (Sylvester adjugate in y, `cQ2a` = 4(n+7)),\n"
            "x-step `Ua·Q1a + Va·Q2a = Da` (reduced Bézout cofactors), with\n"
            f"`Da` = {desc} (`DfacA`).\n"
            "Data: `scripts/p2e_geom_data.json` (Uy, Vy, Q2, cQ2), `scripts/p2e_bezout_R1.json` (R1: U, V, D).\n")
    s = HEADER.format(title="(R1)", mode="R1", file="GeoCertR1.lean", body=body, ns="GeoC1")
    s += (f"/-- y-cofactor of `GeoIn.Gya`. -/\ndef Uya : P3 := {arr3(Uy)}\n\n"
          f"/-- y-cofactor of `GeoIn.Pya`. -/\ndef Vya : P3 := {arr3(Vy)}\n\n"
          f"/-- Q2 (degree 18 in x). -/\ndef Q2a : P2 := {arr2(Q2)}\n\n"
          f"/-- 4(n+7). -/\ndef cQ2a : P2 := {arr2(cQ2)}\n\n"
          f"/-- x-cofactor of `GeoIn.Q1a`. -/\ndef Ua : P2 := {arr2(U)}\n\n"
          f"/-- x-cofactor of `Q2a`. -/\ndef Va : P2 := {arr2(V)}\n\n"
          f"/-- D_R1 (free of x). -/\ndef Da : P2 := {arr2(D)}\n\n"
          f"/-- The factor product of D_R1. -/\ndef DfacA : P1 := {fac}\n\n"
          "theorem y_check : check3 Uya GeoIn.Gya Vya GeoIn.Pya [mul2 cQ2a Q2a] = true := by decide +kernel\n\n"
          "theorem x_check : check2 Ua GeoIn.Q1a Va Q2a Da = true := by decide +kernel\n\n"
          "theorem D_check : isZero1 (add1 (Da.headD []) (neg1 DfacA)) = true ∧ Da.length = 1 := by\n"
          "  decide +kernel\n\n"
          "end RK.ThmA.GeoC1\n")
    return s


def gen_R23():
    GI = lean_defs(os.path.join(LEAN, "RKBound/P2/ThmA/GeoInput.lean"))
    s_defs, descs = "", []
    for row, k in (("R2", "2"), ("R3", "3")):
        C = json.load(open(os.path.join(HERE, f"p2e_bezout_{row}.json")))[row]["psi"]
        U, V, D = (dict_of_json(C[f]) for f in ("U", "V", "D"))
        Th, Vp = dict_of_P2(GI[f"{row}Th"]), dict_of_P2(GI[f"{row}Vpsi"])
        assert dadd(dmul(U, Th), dmul(V, Vp), dneg(D)) == {}, f"{row} identity fails"
        fac, desc = factor_product(D, f"D_{k}")
        log(f"  {row}: U' {size(U)}; V' {size(V)}; D {size(D)}")
        descs.append(f"`D{k}a` = {desc} (`D{k}facA`)")
        s_defs += (f"/-- ({row}) cofactor of `GeoIn.{row}Th`. -/\ndef U{k}a : P2 := {arr2(U)}\n\n"
                   f"/-- ({row}) cofactor of `GeoIn.{row}Vpsi`. -/\ndef V{k}a : P2 := {arr2(V)}\n\n"
                   f"/-- D_{k} (free of x). -/\ndef D{k}a : P2 := {arr2(D)}\n\n"
                   f"/-- The factor product of D_{k}. -/\ndef D{k}facA : P1 := {fac}\n\n")
    body = ("(R2), (R3): `U2a·R2Th + V2a·R2Vpsi = D2a` and `U3a·R3Th + V3a·R3Vpsi = D3a` (reduced Bézout\n"
            f"cofactors), with {descs[0]} and\n{descs[1]}.\n"
            "Data: `scripts/p2e_bezout_R2.json`, `scripts/p2e_bezout_R3.json` (key psi: U, V, D).\n")
    s = HEADER.format(title="(R2) and (R3)", mode="R23", file="GeoCertR23.lean", body=body, ns="GeoC23")
    s += s_defs
    for row, k in (("R2", "2"), ("R3", "3")):
        s += (f"theorem {row}_check : check2 U{k}a GeoIn.{row}Th V{k}a GeoIn.{row}Vpsi D{k}a = true := by\n"
              "  decide +kernel\n\n"
              f"theorem D{k}_check : isZero1 (add1 (D{k}a.headD []) (neg1 D{k}facA)) = true ∧ D{k}a.length = 1 := by\n"
              "  decide +kernel\n\n")
    s += "end RK.ThmA.GeoC23\n"
    return s


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "R1":
        out = gen_R1()
    elif mode == "R23":
        out = gen_R23()
    else:
        sys.exit("usage: p2e_gen_cert.py R1|R23 > file.lean")
    sys.stdout.write(out)
    log(f"  {mode}: {len(out.encode())} bytes written")
