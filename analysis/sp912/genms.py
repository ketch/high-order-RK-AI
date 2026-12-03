"""Fast generator of the spine system Sp(p,s) as an msolve input file (no sympy).

Reduced variables (stage 1 drops out, see spinejit.py): c_i (i=2..s), a_ij (2<=j<i<=s), b_i (i=2..s).
Equations: (m!/z) * sum_i b_i v_w[i] - 1 = 0 for every spine word w (orders 2..p); integer coefficients.
For weight n (Butcher's S_n): ((n+m)!/z) b.v_w - 1.

usage: python genms.py p s out.ms [char=65521] [n=0] [fix=c12=1,b3=0,...] [sat=c12-1,...] [order=cab|bac] [d1=1]
   d1=1: branch c_s = 1 and D(1) (see d1sys.py): drop words whose leftmost letter is A and add
         D(1)_j = b_j (1 - c_j) - sum_{i>j} b_i a_ij = 0 for j = 2..s-1 (requires fix=c<s>=1).
   fix:  substitute variables by integer constants (e.g. c12=1)
   sat:  add t_k*(expr)-1 = 0 for each linear expr "v-k" or "v" (expr != 0); new variables t1, t2, ...
Polynomials are dicts {exponent tuple: int}.
"""
import sys, itertools, math
from collections import defaultdict

def main():
    p, s, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    opt = dict(a.split("=", 1) for a in sys.argv[4:])
    ch = int(opt.get("char", 65521)); n = int(opt.get("n", 0))
    fix = {}
    if opt.get("fix"):
        for f in opt["fix"].split(","):
            k, v = f.split("="); fix[k] = int(v)
    sats = opt["sat"].split(",") if opt.get("sat") else []
    names = [f"c{i}" for i in range(2, s + 1)] + [f"a{i}_{j}" for i in range(3, s + 1) for j in range(2, i)] \
        + [f"b{i}" for i in range(2, s + 1)]
    free = [v for v in names if v not in fix] + [f"t{k+1}" for k in range(len(sats))]
    if opt.get("order") == "bac":  # b first (largest in DRL)
        free = [v for v in free if v.startswith("b")] + [v for v in free if not v.startswith("b")]
    idx = {v: k for k, v in enumerate(free)}
    N = len(free)
    one = tuple([0] * N)

    def var(name):
        if name in fix:
            return {one: fix[name]} if fix[name] != 0 else {}
        e = [0] * N; e[idx[name]] = 1
        return {tuple(e): 1}

    def mul(P, Q):
        R = defaultdict(int)
        for e1, c1 in P.items():
            for e2, c2 in Q.items():
                R[tuple(a + b for a, b in zip(e1, e2))] += c1 * c2
        return {e: c for e, c in R.items() if c}

    def add_into(R, P, f=1):
        for e, c in P.items():
            R[e] = R.get(e, 0) + f * c
        return R

    c = [None, {}] + [var(f"c{i}") for i in range(2, s + 1)]  # 1-based, c[1] = 0
    a = {(i, j): var(f"a{i}_{j}") for i in range(3, s + 1) for j in range(2, i)}
    b = [None, None] + [var(f"b{i}") for i in range(2, s + 1)]
    eqs = []
    level = {(): [None, {}] + [c[i] for i in range(2, s + 1)]}
    for m in range(2, p + 1):
        new = {}
        for w, v in level.items():
            if opt.get("d1") == "1" and w and w[-1] == "A":
                pass
            else:
                eqs.append(None)  # placeholder, filled below
            z = 1
            for k, chh in enumerate(w):
                if chh == "C": z *= (k + 2)
            coef = math.factorial(n + m) // z
            assert coef * z == math.factorial(n + m)
            E = {}
            for i in range(2, s + 1):
                add_into(E, mul(b[i], v[i]), coef)
            E[one] = E.get(one, 0) - 1
            E = {e: cc for e, cc in E.items() if cc}
            if eqs and eqs[-1] is None:
                eqs[-1] = E
            if m < p:
                vA = [None, {}, {}]
                for i in range(3, s + 1):
                    R = {}
                    for j in range(2, i):
                        add_into(R, mul(a[(i, j)], v[j]))
                    vA.append({e: cc for e, cc in R.items() if cc})
                vC = [None, {}] + [mul(c[i], v[i]) for i in range(2, s + 1)]
                new[w + ("A",)] = vA; new[w + ("C",)] = vC
        level = new
    if opt.get("d1") == "1":
        assert fix.get(f"c{s}") == 1
        for j in range(2, s):
            E = add_into({}, mul(b[j], c[j]), -1)
            add_into(E, b[j])
            for i in range(j + 1, s + 1):
                add_into(E, mul(b[i], a[(i, j)]) if (i, j) in a else {}, -1)
            eqs.append({e: cc for e, cc in E.items() if cc})
    for k, sexpr in enumerate(sats):
        # linear expression: "name" or "name-int" or "name+int"
        import re
        mm = re.fullmatch(r"([a-z0-9_]+)([+-]\d+)?", sexpr)
        L = dict(var(mm.group(1)))
        if mm.group(2):
            L[one] = L.get(one, 0) + int(mm.group(2))
        T = var(f"t{k+1}")
        E = mul(T, L); E[one] = E.get(one, 0) - 1
        eqs.append({e: cc for e, cc in E.items() if cc})
    eqs = [E for E in eqs if E]

    def fmt(E):
        terms = []
        for e, cc in E.items():
            mon = "*".join(f"{free[k]}^{x}" if x > 1 else free[k] for k, x in enumerate(e) if x)
            terms.append(f"{cc}*{mon}" if mon else f"{cc}")
        return "+".join(terms).replace("+-", "-")
    with open(out, "w") as f:
        f.write(",".join(free) + "\n" + str(ch) + "\n" + ",\n".join(fmt(E) for E in eqs) + "\n")
    print(f"Sp({p},{s}) n={n}: {len(eqs)} equations, {N} unknowns, {sum(len(E) for E in eqs)} terms -> {out}")

main()
