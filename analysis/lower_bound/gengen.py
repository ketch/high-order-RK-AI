"""msolve input for generalized spine schemes (Butcher 1975 style, general weights).

Scheme with k stages, indexed 1..k: A strictly lower triangular (a_ij, i > j), diagonal C = diag(c),
weights b, innermost vector d.  Conditions, for every word w in {A, C} with |w| <= N:
        b^T w d = int_0^1 omega(t) (w . h)(t) dt          (A -> J = int_0^t, C -> multiplication by t)
omega (left weight) and h (right function, h(0) = 0 not required) are polynomials whose coefficients
may be unknowns.  An explicit RK method's spine system Sp_n(p, s) is the case k = s-1 (stages 2..s),
N = p-2, omega = (1-t)^n/n!, h = t, d = c ("rk" option).

usage: python gengen.py N k out.ms OMEGA H [rk=1] [gauge=d|b|sub] [char=0] [extra=f1;f2] [sat=e1;e2]
                                            [satlast=e] [first=v1,v2]
   OMEGA, H: coefficients of t^0, t^1, ... separated by ':' (rational numbers or variable names).
   rk=1: d_i = c_i (no d unknowns).
   gauge: fix the diagonal-scaling freedom (A -> S A S^-1, b -> S^-1 b, d -> S d), valid only on the
          part of the variety where the fixed quantities are nonzero:
          d: d_i = 1 for all i;  b: b_i = 1;  sub: a_{i,i-1} = 1 (i >= 2) and d_1 = 1.
   Variables: c1..ck, a{i}_{j}, b1..bk, d1..dk (unless fixed), weight variables, T1.. (sat).
   All extra/sat/satlast expressions are expanded (msolve misreads parentheses).
"""
import sys, math
from fractions import Fraction as F
from collections import defaultdict
import sympy


def parse(sx):
    out = []
    for x in sx.split(":"):
        try:
            out.append(F(x))
        except ValueError:
            out.append(x)
    return out


def main():
    N, k, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    om, hh = parse(sys.argv[4]), parse(sys.argv[5])
    opt = dict(a.split("=", 1) for a in sys.argv[6:])
    ch = int(opt.get("char", 0)); rk = opt.get("rk") == "1"; gauge = opt.get("gauge", "")
    sats = opt["sat"].split(";") if opt.get("sat") else []
    extras = opt["extra"].split(";") if opt.get("extra") else []
    fixed = {}
    if gauge == "d":
        fixed.update({f"d{i}": F(1) for i in range(1, k + 1)})
    elif gauge == "b":
        fixed.update({f"b{i}": F(1) for i in range(1, k + 1)})
    elif gauge == "sub":
        fixed.update({f"a{i}_{i-1}": F(1) for i in range(2, k + 1)}); fixed["d1"] = F(1)
    assert not (rk and gauge in ("d", "sub")), "rk=1 has no gauge freedom left in d"
    base = [f"c{i}" for i in range(1, k + 1)] + [f"a{i}_{j}" for i in range(2, k + 1) for j in range(1, i)] \
        + [f"b{i}" for i in range(1, k + 1)] + ([] if rk else [f"d{i}" for i in range(1, k + 1)])
    wv = [x for x in om + hh if isinstance(x, str)]
    wv = list(dict.fromkeys(wv))
    names = [v for v in base if v not in fixed] + wv + [f"T{q+1}" for q in range(len(sats))]
    if opt.get("first"):
        fst = opt["first"].split(",")
        names = fst + [v for v in names if v not in fst]
    idx = {v: q for q, v in enumerate(names)}
    M = len(names); one = tuple([0] * M)

    def var(name):
        if name in fixed:
            return {one: fixed[name]} if fixed[name] else {}
        e = [0] * M; e[idx[name]] = 1
        return {tuple(e): F(1)}

    def const(x):
        return {one: x} if x else {}

    def mul(P, Q):
        R = defaultdict(F)
        for e1, c1 in P.items():
            for e2, c2 in Q.items():
                R[tuple(a + b for a, b in zip(e1, e2))] += c1 * c2
        return {e: c for e, c in R.items() if c}

    def add(P, Q, f=F(1)):
        R = dict(P)
        for e, c in Q.items():
            R[e] = R.get(e, 0) + f * c
        return {e: c for e, c in R.items() if c}

    c = [None] + [var(f"c{i}") for i in range(1, k + 1)]
    a = {(i, j): var(f"a{i}_{j}") for i in range(2, k + 1) for j in range(1, i)}
    b = [None] + [var(f"b{i}") for i in range(1, k + 1)]
    d = [None] + ([c[i] for i in range(1, k + 1)] if rk else [var(f"d{i}") for i in range(1, k + 1)])
    omp = [var(x) if isinstance(x, str) else const(x) for x in om]
    # exact images: polynomials in t whose coefficients are polynomials in the unknowns (from h)
    hp = [var(x) if isinstance(x, str) else const(x) for x in hh]
    eqs = []
    level = {(): ([None] + d[1:], hp)}
    for L in range(0, N + 1):
        new = {}
        for w, (v, pw) in level.items():
            E = {}
            for i in range(1, k + 1):
                E = add(E, mul(b[i], v[i]))
            # - int omega * pw = - sum_{j,l} omega_j pw_l / (j+l+1)
            for j, oj in enumerate(omp):
                for l, pl in enumerate(pw):
                    E = add(E, mul(oj, pl), F(-1, j + l + 1))
            if E:
                den = 1
                for cc in E.values():
                    den = den * cc.denominator // math.gcd(den, cc.denominator)
                eqs.append({e: int(cc * den) for e, cc in E.items()})
            if L < N:
                vA = [None, {}]
                for i in range(2, k + 1):
                    R = {}
                    for j in range(1, i):
                        R = add(R, mul(a[(i, j)], v[j]))
                    vA.append(R)
                vC = [None] + [mul(c[i], v[i]) for i in range(1, k + 1)]
                pA = [{}] + [{e: cc / (l + 1) for e, cc in pl.items()} for l, pl in enumerate(pw)]
                pC = [{}] + list(pw)
                new[w + ("A",)] = (vA, pA); new[w + ("C",)] = (vC, pC)
        level = new

    def fmt(E):
        terms = []
        for e, cc in E.items():
            mon = "*".join(f"{names[q]}^{x}" if x > 1 else names[q] for q, x in enumerate(e) if x)
            terms.append(f"{cc}*{mon}" if mon else f"{cc}")
        return "+".join(terms).replace("+-", "-")
    lines = [fmt(E) for E in eqs]
    syms = {v: sympy.Symbol(v) for v in names}
    subs = {sympy.Symbol(v): sympy.Rational(x.numerator, x.denominator) for v, x in fixed.items()}

    def expand(sx):
        ex = sympy.expand(sympy.sympify(sx, locals={**syms, **{v: sympy.Symbol(v) for v in fixed}}).subs(subs))
        P = sympy.Poly(ex, *[syms[v] for v in names])
        den = 1
        for _, cf in P.terms():
            den = sympy.ilcm(den, sympy.Rational(cf).q)
        terms = []
        for mon, cf in P.terms():
            cf = cf * den
            m = "*".join(f"{names[q]}^{x}" if x > 1 else names[q] for q, x in enumerate(mon) if x)
            terms.append(f"{int(cf)}*{m}" if m else f"{int(cf)}")
        return "+".join(terms).replace("+-", "-")
    for q, sx in enumerate(sats):
        lines.append(expand(f"T{q+1}*({sx})-1"))
    lines += [expand(sx) for sx in extras]
    if opt.get("satlast"):
        lines.append(expand(opt["satlast"]))
    for L in lines:
        assert "(" not in L and ")" not in L and L
    with open(out, "w") as f:
        f.write(",".join(names) + "\n" + str(ch) + "\n" + ",\n".join(lines) + "\n")
    print(f"gen. scheme N={N} k={k} omega={sys.argv[4]} h={sys.argv[5]} rk={rk} gauge={gauge or '-'}: "
          f"{len(lines)} equations, {M} unknowns -> {out}")


main()
