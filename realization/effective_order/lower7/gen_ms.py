"""Write the effective-order system of an explicit s-stage RK method as an msolve input over GF(P).

Unknowns: c_2..c_s (c = A1, so a_i1 = c_i - sum_{j>=2} a_ij is eliminated), a_ij (i > j >= 2), b_1..b_s,
and beta(t) for the trees t of order 2..p-1 (beta(.) = 0; beta on order p cancels).
Equations: (alpha*beta)(t) - (beta*e)(t) = 0 for all trees t with |t| <= p (product: alpha first),
with alpha(t) = b^T Phi(t).
Options: d1 -> add D(1): sum_i b_i a_ij + b_j c_j - b_j = 0 for every j (c_1 = 0).
         lin -> only caterpillar trees (linear problems y' = M(t) y; Hopf subalgebra).
All coefficients are reduced modulo P before printing (msolve 0.11 misreads |coef| >= 2^31); no
parentheses are written (msolve misreads them); both asserted.

Usage: python3 gen_ms.py s p [d1] [lin] [P=...] > file.ms
Tree conventions and the coproduct are imported from ../trees.py (checked there by selftest()).
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from trees import trees_of_order, coproduct, order, gamma
from sympy.polys.rings import ring
from sympy.polys.domains import GF


def is_caterpillar(t):
    # every vertex has at most one non-leaf child
    nonleaf = [c for c in t if c != ()]
    return len(nonleaf) <= 1 and all(is_caterpillar(c) for c in nonleaf)


def build(s, p, d1=False, lin=False, P=2147483629):
    trees = [t for n in range(1, p + 1) for t in trees_of_order(n) if (not lin or is_caterpillar(t))]
    btrees = [t for t in trees if 2 <= order(t) <= p - 1]
    names = [f"c{i}" for i in range(2, s + 1)]
    names += [f"a{i}_{j}" for i in range(3, s + 1) for j in range(2, i)]
    names += [f"b{i}" for i in range(1, s + 1)]
    names += [f"z{k}" for k in range(len(btrees))]
    R, *gens = ring(",".join(names), GF(P))
    V = dict(zip(names, gens))
    c = [R(0)] + [V[f"c{i}"] for i in range(2, s + 1)]
    A = [[R(0)] * s for _ in range(s)]
    for i in range(3, s + 1):
        for j in range(2, i):
            A[i - 1][j - 1] = V[f"a{i}_{j}"]
    for i in range(2, s + 1):
        A[i - 1][0] = c[i - 1] - sum((A[i - 1][j] for j in range(1, i - 1)), R(0))
    b = [V[f"b{i}"] for i in range(1, s + 1)]
    beta = {(): R(0)}
    for k, t in enumerate(btrees):
        beta[t] = V[f"z{k}"]
    # Phi and alpha
    phi, alpha = {}, {}
    for t in trees:
        if t == ():
            v = [R(1)] * s
        else:
            v = [R(1)] * s
            for ch in t:
                w = c if ch == () else [sum((A[i][j] * phi[ch][j] for j in range(i)), R(0)) for i in range(s)]
                v = [v[i] * w[i] for i in range(s)]
        phi[t] = v
        alpha[t] = sum((b[i] * v[i] for i in range(s)), R(0))
    e = {t: R(1) / R(gamma(t)) for t in trees}
    tset = set(trees)

    def bval(u):
        return beta.get(u, R(0)) if order(u) < p else R(0)

    eqs = []
    for t in trees:
        lhs = R(0)
        rhs = R(0)
        for (f, tr), m in coproduct(t).items():
            # alpha*beta: alpha(forest) beta(trunk)
            v = R(m)
            for u in f:
                v = v * alpha[u]
            if tr is not None:
                v = v * bval(tr)
            lhs += v
            # beta*e: beta(forest) e(trunk)
            w = R(m)
            for u in f:
                w = w * bval(u)
            if tr is not None:
                w = w * e[tr]
            rhs += w
        eqs.append(lhs - rhs)
    if d1:
        for j in range(s):
            eqs.append(sum((b[i] * A[i][j] for i in range(s)), R(0)) + b[j] * c[j] - b[j])
    eqs = [q for q in eqs if q != 0]
    return names, eqs, P


def poly_str(q, names, P):
    terms = []
    for mon, coef in q.terms():
        cc = int(coef) % P
        assert 0 <= cc < P
        fac = [str(cc)] if cc != 1 or all(e == 0 for e in mon) else []
        for nm, ex in zip(names, mon):
            if ex == 1:
                fac.append(nm)
            elif ex > 1:
                fac.append(f"{nm}^{ex}")
        terms.append("*".join(fac))
    out = "+".join(terms)
    assert "(" not in out and ")" not in out
    return out


if __name__ == "__main__":
    s, p = int(sys.argv[1]), int(sys.argv[2])
    opts = sys.argv[3:]
    P = 2147483629
    for o in opts:
        if o.startswith("P="):
            P = int(o[2:])
    names, eqs, P = build(s, p, d1="d1" in opts, lin="lin" in opts, P=P)
    print(",".join(names))
    print(P)
    print(",\n".join(poly_str(q, names, P) for q in eqs))
    sys.stderr.write(f"{len(names)} variables, {len(eqs)} equations, P = {P}\n")
