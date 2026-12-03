"""msolve input for G(omega; p, s) with a polynomial weight whose coefficients may be unknowns.

G(omega; p, s): b^T w c = int_0^1 omega(t) (w . t)(t) dt for all words w in {A, C}, |w| <= p-2
(A -> J = int_0^t, C -> multiplication by t).  Reduced variables c_i (i=2..s), a_ij (2<=j<i<=s),
b_i (i=2..s), as in analysis/sp912/genms.py.

usage: python genweight.py p s out.ms OMEGA [char=0] [sat=e1;e2] [extra=f1;f2] [first=v1,v2]
   OMEGA: coefficients of t^0, t^1, ... separated by ':'; each is a rational number or a variable name
          (e.g. "q0:q1:q2:1" is q0 + q1 t + q2 t^2 + t^3, with unknowns q0, q1, q2).
   sat: expressions e_k to be made nonzero (adds T_k*e_k - 1 with new unknowns T1, T2, ...).
   extra: further polynomial equations, verbatim (msolve syntax).
   first: variables to put first in the variable order (largest in grevlex).
   satlast: a polynomial written as the LAST input line, for msolve -S (f4sat): msolve then
        computes the saturation of the ideal of the other lines by it (32-bit prime fields only).
"""
import sys, math
from fractions import Fraction as F
from collections import defaultdict


def main():
    p, s, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    om = []
    for x in sys.argv[4].split(":"):
        try:
            om.append(F(x))
        except ValueError:
            om.append(x)
    opt = dict(a.split("=", 1) for a in sys.argv[5:])
    ch = int(opt.get("char", 0))
    sats = opt["sat"].split(";") if opt.get("sat") else []
    extras = opt["extra"].split(";") if opt.get("extra") else []
    wv = [x for x in om if isinstance(x, str)]
    names = [f"c{i}" for i in range(2, s + 1)] + [f"a{i}_{j}" for i in range(3, s + 1) for j in range(2, i)] \
        + [f"b{i}" for i in range(2, s + 1)] + wv + [f"T{k+1}" for k in range(len(sats))]
    if opt.get("first"):
        fst = opt["first"].split(",")
        names = fst + [v for v in names if v not in fst]
    idx = {v: k for k, v in enumerate(names)}
    N = len(names); one = tuple([0] * N)

    def var(name):
        e = [0] * N; e[idx[name]] = 1
        return {tuple(e): F(1)}

    def mul(P, Q):
        R = defaultdict(F)
        for e1, c1 in P.items():
            for e2, c2 in Q.items():
                R[tuple(a + b for a, b in zip(e1, e2))] += c1 * c2
        return {e: c for e, c in R.items() if c}

    def add_into(R, P, f=1):
        for e, c in P.items():
            R[e] = R.get(e, 0) + f * c
        return R

    c = [None, {}] + [var(f"c{i}") for i in range(2, s + 1)]
    a = {(i, j): var(f"a{i}_{j}") for i in range(3, s + 1) for j in range(2, i)}
    b = [None, None] + [var(f"b{i}") for i in range(2, s + 1)]
    omp = [({one: x} if x != 0 else {}) if not isinstance(x, str) else var(x) for x in om]
    eqs = []
    level = {(): ([None, {}] + [c[i] for i in range(2, s + 1)], [F(0), F(1)])}
    for m in range(2, p + 1):
        new = {}
        for w, (v, pw) in level.items():
            E = {}
            for i in range(2, s + 1):
                add_into(E, mul(b[i], v[i]))
            for j, oj in enumerate(omp):  # - sum_j omega_j int t^j pw
                mom = sum(cf / (k + j + 1) for k, cf in enumerate(pw))
                add_into(E, oj, -mom)
            E = {e: cc for e, cc in E.items() if cc}
            den = 1
            for cc in E.values():
                den = den * cc.denominator // math.gcd(den, cc.denominator)
            eqs.append({e: int(cc * den) for e, cc in E.items()})
            if m < p:
                vA = [None, {}, {}]
                for i in range(3, s + 1):
                    R = {}
                    for j in range(2, i):
                        add_into(R, mul(a[(i, j)], v[j]))
                    vA.append({e: cc for e, cc in R.items() if cc})
                vC = [None, {}] + [mul(c[i], v[i]) for i in range(2, s + 1)]
                pA = [F(0)] + [cf / (k + 1) for k, cf in enumerate(pw)]
                pC = [F(0)] + list(pw)
                new[w + ("A",)] = (vA, pA); new[w + ("C",)] = (vC, pC)
        level = new
    eqs = [E for E in eqs if E]

    def fmt(E):
        terms = []
        for e, cc in E.items():
            mon = "*".join(f"{names[k]}^{x}" if x > 1 else names[k] for k, x in enumerate(e) if x)
            terms.append(f"{cc}*{mon}" if mon else f"{cc}")
        return "+".join(terms).replace("+-", "-")
    lines = [fmt(E) for E in eqs]
    # msolve does not parse parentheses correctly (checked: "x*(y-1)-1" is misread), so every
    # extra expression is expanded with sympy and written as a sum of monomials.
    import sympy
    syms = {v: sympy.Symbol(v) for v in names}

    def expand(sx):
        P = sympy.Poly(sympy.expand(sympy.sympify(sx, locals=syms)), *[syms[v] for v in names])
        terms = []
        for mon, cf in P.terms():
            assert cf == int(cf), sx
            m = "*".join(f"{names[k]}^{x}" if x > 1 else names[k] for k, x in enumerate(mon) if x)
            terms.append(f"{int(cf)}*{m}" if m else f"{int(cf)}")
        return "+".join(terms).replace("+-", "-")
    for k, sx in enumerate(sats):
        lines.append(expand(f"T{k+1}*({sx})-1"))
    lines += [expand(sx) for sx in extras]
    if opt.get("satlast"):  # for msolve -S (f4sat): saturate by this polynomial, written last
        lines.append(expand(opt["satlast"]))
    for L in lines:
        assert "(" not in L and ")" not in L
    with open(out, "w") as f:
        f.write(",".join(names) + "\n" + str(ch) + "\n" + ",\n".join(lines) + "\n")
    print(f"G(p={p},s={s}, omega={sys.argv[4]}): {len(lines)} equations, {N} unknowns -> {out}")


main()
