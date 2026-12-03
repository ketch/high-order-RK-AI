"""msolve input for the spine system with a polynomial left weight omega(t) (possibly alpha-dependent).

System G(omega; p, s): for every word w in {A, C} with |w| <= p-2,
        b^T w c = int_0^1 omega(t) (w . t)(t) dt      (A -> J = int_0^t,  C -> multiplication by t)
with reduced variables c_i (i=2..s), a_ij (2<=j<i<=s), b_i (i=2..s) as in analysis/sp912/genms.py.
omega = alpha*W1 - W2 with alpha an extra variable 'al' (W1, W2 given as coefficient lists), or a
fixed omega.  Equations are scaled to integer coefficients.

usage: python genalpha.py p s out.ms W1 W2 [char=0] [fix=c7=1,...] [sat=expr,...] [extra=poly,...]
   W1, W2: comma-free coefficient lists like "1" or "0:1" (= t) or "1:-1" (= 1-t); W1 = none for a
           fixed weight omega = -W2 ... to avoid sign confusion use W1=none and W2 given as -omega.
   sat: polynomial expressions e (in msolve syntax, over the variables) to be made nonzero: adds
        t_k * e - 1 = 0 with a new variable t_k.
   extra: extra polynomial equations (msolve syntax), appended verbatim.
   order: variable order 'default' (c, a, b, al, t) or 'al_first'.
"""
import sys, math, re
from fractions import Fraction as F
from collections import defaultdict


def parse_poly(sx):
    return [F(x) for x in sx.split(":")]


def main():
    p, s, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    W1 = None if sys.argv[4] == "none" else parse_poly(sys.argv[4])
    W2 = parse_poly(sys.argv[5])
    opt = dict(a.split("=", 1) for a in sys.argv[6:])
    ch = int(opt.get("char", 0))
    fix = {}
    if opt.get("fix"):
        for f in opt["fix"].split(","):
            k, v = f.split("="); fix[k] = F(v)
    sats = opt["sat"].split(";") if opt.get("sat") else []
    extras = opt["extra"].split(";") if opt.get("extra") else []
    names = [f"c{i}" for i in range(2, s + 1)] + [f"a{i}_{j}" for i in range(3, s + 1) for j in range(2, i)] \
        + [f"b{i}" for i in range(2, s + 1)] + (["al"] if W1 is not None else [])
    free = [v for v in names if v not in fix] + [f"t{k+1}" for k in range(len(sats))]
    if opt.get("order") == "al_first" and "al" in free:
        free = ["al"] + [v for v in free if v != "al"]
    idx = {v: k for k, v in enumerate(free)}
    N = len(free); one = tuple([0] * N)

    def var(name):
        if name in fix:
            return {one: fix[name]} if fix[name] != 0 else {}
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

    def int01(poly):
        return sum(cf / (k + 1) for k, cf in enumerate(poly))

    def pmul(P, Q):
        r = [F(0)] * (len(P) + len(Q) - 1)
        for i, x in enumerate(P):
            for j, y in enumerate(Q):
                r[i + j] += x * y
        return r

    c = [None, {}] + [var(f"c{i}") for i in range(2, s + 1)]
    a = {(i, j): var(f"a{i}_{j}") for i in range(3, s + 1) for j in range(2, i)}
    b = [None, None] + [var(f"b{i}") for i in range(2, s + 1)]
    al = var("al") if W1 is not None else None
    eqs = []
    level = {(): ([None, {}] + [c[i] for i in range(2, s + 1)], [F(0), F(1)])}
    for m in range(2, p + 1):
        new = {}
        for w, (v, pw) in level.items():
            E = {}
            for i in range(2, s + 1):
                add_into(E, mul(b[i], v[i]))
            # target: alpha*Phi(W1) - Phi(W2)
            t2 = int01(pmul(W2, pw))
            add_into(E, {one: t2})
            if W1 is not None:
                t1 = int01(pmul(W1, pw))
                add_into(E, mul(al, {one: -t1}))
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
            mon = "*".join(f"{free[k]}^{x}" if x > 1 else free[k] for k, x in enumerate(e) if x)
            terms.append(f"{cc}*{mon}" if mon else f"{cc}")
        return "+".join(terms).replace("+-", "-")
    lines = [fmt(E) for E in eqs]
    for k, sx in enumerate(sats):
        lines.append(f"t{k+1}*({sx})-1")
    lines += extras
    with open(out, "w") as f:
        f.write(",".join(free) + "\n" + str(ch) + "\n" + ",\n".join(lines) + "\n")
    print(f"G(p={p},s={s}): {len(lines)} equations, {N} unknowns -> {out}")


main()
