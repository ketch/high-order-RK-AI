"""Effective-order system in the form linear in the weights b, over GF(P), for msolve.

With g = beta^(-1) (a character, g(.) = 0), alpha*beta = beta*e is equivalent to g*alpha = e*g. Since alpha is the
second factor, every equation
    sum_{cuts (f, R) of t} m * g(f) * alpha(R)  -  sum_{cuts (f, R) of t} m * e(f) * g(R) = 0      (|t| <= p)
is linear in alpha, hence linear in b (alpha(R) = b^T Phi(R); alpha(empty) = g(empty) = 1). g(t) cancels, so the
unknowns are g on the trees of order 2..p-1 (NOTES2.md, Section 3.1).

Options:
  d1     D(1) case: adds b^T (A + C - I) = 0 and c_s = 1, and puts g in the subgroup H_(p-2)
         (g([v]) = -g(v o .) for |v| <= p-2; NOTES.md Theorem 3 and Corollary 2), which removes the unknowns
         g([v]). Fixing c_s = 1 loses no D(1) solution when s = p: the D(1) equation for column s is
         b_s (c_s - 1) = 0, and b_s != 0 because b_s = 0 would make the stability function of degree < p,
         contradicting R(z) = e^z + O(z^(p+1)) (checker B, ../../checks/effective_order2_b/CHECK.md, item 4).
         For s > p this restriction is not justified.
  stab   adds the stability-function equations b^T A^(k-1) 1 = 1/k!, k = 1..p (they lie in the ideal).
  rab    adds w * b_s * c_2 * prod a_(i+1,i) - 1 = 0 (nonzero, forced when s = p; new unknown w).
  slice=k  adds k random affine-linear equations in the tableau unknowns (for positive controls only).
  lin    caterpillar trees only (linear problems).
Unknowns: c_2..c_s, a_ij (3 <= i <= s, 2 <= j < i; a_i1 = c_i - sum), b_1..b_s, g on trees (see above).
Coefficients reduced modulo P, no parentheses written (asserted).

Usage: python3 gen_gform.py s p [d1] [stab] [rab] [slice=k] [lin] [P=...] [seed=...] > file.ms
"""
import sys, os, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lower7'))
from trees import trees_of_order, coproduct, order, gamma
from sympy.polys.rings import ring
from sympy.polys.domains import GF
from gen_ms import is_caterpillar, poly_str


def graft_leaf(u):
    return tuple(sorted(u + ((),)))


def build(s, p, d1=False, stab=False, rab=False, nslice=0, lin=False, P=2147483629, seed=1):
    keep = (lambda t: is_caterpillar(t)) if lin else (lambda t: True)
    trees = [t for n in range(1, p + 1) for t in trees_of_order(n) if keep(t)]
    names = [f"c{i}" for i in range(2, s + 1) if not (d1 and i == s)]
    names += [f"a{i}_{j}" for i in range(3, s + 1) for j in range(2, i)]
    names += [f"b{i}" for i in range(1, s + 1)]
    ntab = len(names)
    # g unknowns
    gtrees = [t for t in trees if 2 <= order(t) <= p - 1]
    if d1:
        # [v] = single-child root; expressed by v o . when |v| <= p-2
        def is_single(t):
            return len(t) == 1
        gfree = [t for t in gtrees if not is_single(t)]
    else:
        gfree = gtrees
    gnames = [f"g{k}" for k in range(len(gfree))]
    extra = ["w"] if rab else []
    allnames = names + gnames + extra
    R, *gens = ring(",".join(allnames), GF(P))
    V = dict(zip(allnames, gens))
    gv = {t: V[f"g{k}"] for k, t in enumerate(gfree)}

    def g(t):
        if t == ():
            return R(0)
        if order(t) >= p:
            raise ValueError("g on order >= p requested")
        if d1 and len(t) == 1:
            v = t[0]
            if v == ():
                return R(0)          # g([.]) = -g([.]) = 0
            return -g(graft_leaf(v))
        return gv[t]

    c = [R(0)] + [(R(1) if (d1 and i == s) else V[f"c{i}"]) for i in range(2, s + 1)]
    A = [[R(0)] * s for _ in range(s)]
    for i in range(3, s + 1):
        for j in range(2, i):
            A[i - 1][j - 1] = V[f"a{i}_{j}"]
    for i in range(2, s + 1):
        A[i - 1][0] = c[i - 1] - sum((A[i - 1][j] for j in range(1, i - 1)), R(0))
    b = [V[f"b{i}"] for i in range(1, s + 1)]
    phi, alpha = {}, {}
    for t in trees:
        v = [R(1)] * s
        for ch in t:
            w = c if ch == () else [sum((A[i][j] * phi[ch][j] for j in range(i)), R(0)) for i in range(s)]
            v = [v[i] * w[i] for i in range(s)]
        phi[t] = v
        alpha[t] = sum((b[i] * v[i] for i in range(s)), R(0))
    e = {t: R(1) / R(gamma(t)) for t in trees}

    def cond(t):
        q = R(0)
        for (f, tr), m in coproduct(t).items():
            # g * alpha: g on the forest, alpha on the trunk
            v = R(m)
            for u in f:
                v = v * (g(u) if order(u) < p else R(0))
            if any(order(u) >= p for u in f):
                v = None
            if v is not None:
                q += v * (alpha[tr] if tr is not None else R(1))
            # e * g: e on the forest, g on the trunk
            wv = R(m)
            for u in f:
                wv = wv * e[u]
            if tr is None:
                q -= wv
            elif order(tr) < p:
                q -= wv * g(tr)
        return q

    eqs = []
    for t in trees:
        q = cond(t)
        if q != 0:
            eqs.append(q)
    # sanity: the order-p equations do not contain g on order p (cancelled) -- by construction
    if d1:
        for j in range(s):
            q = sum((b[i] * A[i][j] for i in range(s)), R(0)) + b[j] * c[j] - b[j]
            if q != 0:
                eqs.append(q)
    if stab:
        x = [R(1)] * s
        fact = 1
        for k in range(1, p + 1):
            fact *= k
            eqs.append(sum((b[i] * x[i] for i in range(s)), R(0)) - R(1) / R(fact))
            x = [sum((A[i][j] * x[j] for j in range(i)), R(0)) for i in range(s)]
    if rab:
        q = V["w"] * b[s - 1] * c[1]
        for i in range(2, s):
            q = q * A[i][i - 1]
        eqs.append(q - R(1))
    if nslice:
        rng = random.Random(seed)
        tabvars = [V[nm] for nm in names]
        for _ in range(nslice):
            q = R(rng.randrange(1, P))
            for x in tabvars:
                q += R(rng.randrange(0, P)) * x
            eqs.append(q)
    return allnames, eqs, P


if __name__ == "__main__":
    s, p = int(sys.argv[1]), int(sys.argv[2])
    opts = sys.argv[3:]
    P = 2147483629; seed = 1; nslice = 0
    for o in opts:
        if o.startswith("P="):
            P = int(o[2:])
        if o.startswith("seed="):
            seed = int(o[5:])
        if o.startswith("slice="):
            nslice = int(o[6:])
    names, eqs, P = build(s, p, d1="d1" in opts, stab="stab" in opts, rab="rab" in opts, nslice=nslice,
                          lin="lin" in opts, P=P, seed=seed)
    print(",".join(names))
    print(P)
    print(",\n".join(poly_str(q, names, P) for q in eqs))
    deg = max(q.degree(R_) if False else max(sum(m) for m in q.monoms()) for q in eqs for R_ in [None])
    sys.stderr.write(f"{len(names)} variables, {len(eqs)} equations, max total degree {deg}, "
                     f"max terms {max(len(q.terms()) for q in eqs)}, P = {P}\n")
