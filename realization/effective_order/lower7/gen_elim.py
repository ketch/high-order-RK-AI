"""Effective-order system of an explicit s-stage method with beta eliminated, over GF(P), for msolve.

Same unknowns and equations as gen_ms.py, but beta on trees of order n-1 is solved from the order-n equations at
the trees u o . (u of order n-1; Theorem 3 of ../NOTES.md: the coefficient matrix of these rows is triangular when
the u are ordered by decreasing root degree, with diagonal 1 + (number of leaf children of the root of u)).
The remaining T_n - T_{n-1} equations at each order n >= 3 (and the two at orders 1, 2) are polynomials in
(c, a, b) only. b_1 = 1 - sum_{i>=2} b_i (the order-1 condition), so T_p equations in
s(s-1)/2 + s - 1 unknowns (c_2..c_s, a_ij with j >= 2, b_2..b_s); option d1 adds the s equations of D(1).

Usage: python3 gen_elim.py s p [d1] [lin] [P=...] > file.ms
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from trees import trees_of_order, coproduct, order, gamma
from sympy.polys.rings import ring
from sympy.polys.domains import GF
from gen_ms import is_caterpillar, poly_str


def graft_leaf(u):
    return tuple(sorted(u + ((),)))


def build(s, p, d1=False, lin=False, P=2147483629, verbose=True):
    keep = (lambda t: is_caterpillar(t)) if lin else (lambda t: True)
    trees = [t for n in range(1, p + 1) for t in trees_of_order(n) if keep(t)]
    names = [f"c{i}" for i in range(2, s + 1)]
    names += [f"a{i}_{j}" for i in range(3, s + 1) for j in range(2, i)]
    names += [f"b{i}" for i in range(2, s + 1)]  # b1 = 1 - sum of the others (order 1)
    nmain = len(names)
    ztrees = [t for t in trees if 2 <= order(t) <= p - 1]
    znames = [f"z{k}" for k in range(len(ztrees))]
    R, *gens = ring(",".join(names + znames), GF(P))
    V = dict(zip(names + znames, gens))
    zvar = {t: V[f"z{k}"] for k, t in enumerate(ztrees)}
    c = [R(0)] + [V[f"c{i}"] for i in range(2, s + 1)]
    A = [[R(0)] * s for _ in range(s)]
    for i in range(3, s + 1):
        for j in range(2, i):
            A[i - 1][j - 1] = V[f"a{i}_{j}"]
    for i in range(2, s + 1):
        A[i - 1][0] = c[i - 1] - sum((A[i - 1][j] for j in range(1, i - 1)), R(0))
    b = [V[f"b{i}"] for i in range(2, s + 1)]
    b = [R(1) - sum(b, R(0))] + b
    phi, alpha = {}, {}
    for t in trees:
        v = [R(1)] * s
        for ch in t:
            w = c if ch == () else [sum((A[i][j] * phi[ch][j] for j in range(i)), R(0)) for i in range(s)]
            v = [v[i] * w[i] for i in range(s)]
        phi[t] = v
        alpha[t] = sum((b[i] * v[i] for i in range(s)), R(0))
    e = {t: R(1) / R(gamma(t)) for t in trees}
    beta = {(): R(0)}  # solved values (polynomials in the main variables)

    def bval(u):
        if order(u) >= p:
            return R(0)
        return beta[u] if u in beta else zvar[u]

    def cond(t):
        lhs = R(0); rhs = R(0)
        for (f, tr), m in coproduct(t).items():
            v = R(m)
            for u in f:
                v = v * alpha[u]
            if tr is not None:
                v = v * bval(tr)
            lhs += v
            w = R(m)
            for u in f:
                w = w * bval(u)
            if tr is not None:
                w = w * e[tr]
            rhs += w
        return lhs - rhs

    eqs = []
    for n in range(1, p + 1):
        tn = [t for t in trees_of_order(n) if keep(t)]
        E = {t: cond(t) for t in tn}
        if 3 <= n:
            us = [u for u in trees_of_order(n - 1) if keep(u)]
            # pivot rows u o . ; for linear problems (caterpillars) u o . is a caterpillar when u is
            us.sort(key=lambda u: -len(u))  # decreasing root degree
            sol = {}
            for u in us:
                t = graft_leaf(u)
                assert t in E
                q = E[t]
                if sol:
                    q = q.compose([(zvar[w], sol[w]) for w in sol])
                k = q.diff(zvar[u])
                assert k.is_ground and k != 0, (u, k)
                kk = k.LC if hasattr(k, 'LC') else k
                su = (k * zvar[u] - q) * (R(1) / k)
                # su must not contain z of order n-1 (higher root degree already substituted)
                sol[u] = su
                E[t] = None
            for u in us:
                beta[u] = sol[u]
            subs = [(zvar[u], sol[u]) for u in us]
            for t in tn:
                if E[t] is not None:
                    q = E[t].compose(subs)
                    if q != 0:
                        eqs.append(q)
        else:
            for t in tn:
                if E[t] != 0:
                    eqs.append(E[t])
        if verbose:
            sys.stderr.write(f"order {n}: {len(eqs)} equations so far, max terms {max([len(q.terms()) for q in eqs] or [0])}\n")
    if d1:
        for j in range(s):
            eqs.append(sum((b[i] * A[i][j] for i in range(s)), R(0)) + b[j] * c[j] - b[j])
    for q in eqs:
        for mon in q.monoms():
            assert all(x == 0 for x in mon[nmain:]), "beta not fully eliminated"
    return names, nmain, eqs, P, beta


if __name__ == "__main__":
    s, p = int(sys.argv[1]), int(sys.argv[2])
    opts = sys.argv[3:]
    P = 2147483629
    for o in opts:
        if o.startswith("P="):
            P = int(o[2:])
    names, nmain, eqs, P, _ = build(s, p, d1="d1" in opts, lin="lin" in opts, P=P)
    print(",".join(names))
    print(P)
    print(",\n".join(poly_str(q, names, P) for q in eqs))
    sys.stderr.write(f"{len(names)} variables, {len(eqs)} equations, P = {P}\n")
