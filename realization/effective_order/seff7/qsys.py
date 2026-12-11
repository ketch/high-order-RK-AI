"""Effective-order system of an explicit s-stage method in the g-form (linear in b), over QQ.

Same equations as ../eff2/gen_gform.py (g = beta^(-1), g*alpha = e*g through order p, g(.) = 0), but with
rational coefficients, for numerical work and for generators of other formats. Options as there:
  d1    D(1): b^T (A + C - I) = 0, c_s = 1, g in H (g([v]) = -g(v o .)).
  stab  stability equations b^T A^(k-1) 1 = 1/k!, k = 1..p.
  lin   caterpillar trees only.
  newton  Newton chart of nvp.jl (A, b replaced by Ahat, bhat; confluent nodes allowed); b1 = 1 built in.
  rab   list of expressions (in the variable names) required nonzero: w * prod - 1 = 0.
  fam   predicate on trees: restrict to a cut-closed family (famcount.py); g only on the family.
Returns (names, list of sympy PolyElement over QQ, ring).
"""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
sys.path.insert(0, os.path.join(HERE, '..', 'lower7'))
from trees import trees_of_order, coproduct, order, gamma
from gen_ms import is_caterpillar
from sympy.polys.rings import ring
from sympy.polys.domains import QQ


def graft_leaf(u):
    return tuple(sorted(u + ((),)))


def build(s, p, d1=False, stab=False, lin=False, dom=QQ, fam=None, newton=False, rab=None, pn=False):
    keep = (lambda t: is_caterpillar(t)) if lin else (lambda t: True)
    if fam is not None:
        keep0 = keep
        keep = lambda t: keep0(t) and fam(t)
    trees = [t for n in range(1, p + 1) for t in trees_of_order(n) if keep(t)]
    names = [f"c{i}" for i in range(2, s + 1) if not (d1 and i == s)]
    names += [f"a{i}_{j}" for i in range(3, s + 1) for j in range(2, i)]
    if pn:
        names = [("at" if (nm.startswith("a") and nm.endswith("_2")) else "") + (nm[1:] if (nm.startswith("a") and nm.endswith("_2")) else nm) for nm in names]
    names += [f"b{i}" for i in range(1 if not (newton or pn) else 2, s + 1)]
    if pn:
        names = [("bt2" if nm == "b2" else nm) for nm in names]
    gtrees = [t for t in trees if 2 <= order(t) <= p - 1]
    gfree = [t for t in gtrees if not (d1 and len(t) == 1)]
    gnames = [f"g{k}" for k in range(len(gfree))]
    allnames = names + gnames + (["w"] if rab else [])
    R, *gens = ring(",".join(allnames), dom)
    V = dict(zip(allnames, gens))
    gv = {t: V[f"g{k}"] for k, t in enumerate(gfree)}

    def g(t):
        if t == ():
            return R(0)
        assert order(t) < p
        if d1 and len(t) == 1:
            v = t[0]
            if v == ():
                return R(0)
            return -g(graft_leaf(v))
        return gv[t]

    c = [R(0)] + [(R(1) if (d1 and i == s) else V[f"c{i}"]) for i in range(2, s + 1)]
    A = [[R(0)] * s for _ in range(s)]
    assert not (pn and (d1 or newton)), "pn chart: d1 and newton not supported"
    for i in range(3, s + 1):
        for j in range(2, i):
            if pn and j == 2:
                continue
            A[i - 1][j - 1] = V[f"a{i}_{j}"]
    if pn:
        # partial Newton chart: stages 1, 2 in the Newton basis {1, t} of C[t]/(t (t - c_2)); coordinates of a stage
        # vector x: (u0, u1, x_3, ..., x_s) with x_1 = u0, x_2 = u0 + c_2 u1. Unknowns at_i2 = c_2 a_i2, bt2 = c_2 b_2,
        # b_1 + b_2 = 1 - sum_{j>=3} b_j. Coinciding c_2 -> 0 = c_1 is a finite point (derivative stage).
        At = {i: V[f"at{i}_2"] for i in range(3, s + 1)}
        def Aop(x):
            y = [R(0), x[0]] + [R(0)] * (s - 2)
            for i in range(3, s + 1):
                q = (c[i - 1] - sum((A[i - 1][j - 1] for j in range(3, i)), R(0))) * x[0] + At[i] * x[1]
                for j in range(3, i):
                    q += A[i - 1][j - 1] * x[j - 1]
                y[i - 1] = q
            return y
        def mul(x, y):
            return [x[0] * y[0], x[0] * y[1] + x[1] * y[0] + c[1] * x[1] * y[1]] + [x[k] * y[k] for k in range(2, s)]
        bb = [R(1) - sum((V[f"b{j}"] for j in range(3, s + 1)), R(0)), V["bt2"]] + [V[f"b{j}"] for j in range(3, s + 1)]
        one = [R(1), R(0)] + [R(1)] * (s - 2)
        b = bb
    elif newton:
        # Newton chart (nvp.jl): A, b act in the Newton basis N_k = prod_{l<=k} (t - c_l) of C[t]/(f);
        # first column of Ahat = e_2, bhat_1 = 1; products in the algebra via multiplication by t.
        A[1][0] = R(1)
        b = [R(1)] + [V[f"b{i}"] for i in range(2, s + 1)]
        def mul(u, w):
            acc = [u[0] * x for x in w]; v = list(w)
            for k in range(1, s):
                v = [(c[j] - c[k - 1]) * v[j] + (v[j - 1] if j > 0 else R(0)) for j in range(s)]
                acc = [acc[j] + u[k] * v[j] for j in range(s)]
            return acc
        e0 = [R(1)] + [R(0)] * (s - 1)
    else:
        for i in range(2, s + 1):
            A[i - 1][0] = c[i - 1] - sum((A[i - 1][j] for j in range(1, i - 1)), R(0))
        b = [V[f"b{i}"] for i in range(1, s + 1)]
    phi, alpha = {}, {}
    for t in trees:
        if pn:
            v = list(one)
            for ch in t:
                v = mul(v, Aop(phi[ch]))
        elif newton:
            v = list(e0)
            for ch in t:
                v = mul(v, [sum((A[i][j] * phi[ch][j] for j in range(i)), R(0)) for i in range(s)])
        else:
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
            if all(order(u) < p for u in f):
                v = R(m)
                for u in f:
                    v = v * g(u)
                q += v * (alpha[tr] if tr is not None else R(1))
            wv = R(m)
            for u in f:
                wv = wv * e[u]
            if tr is None:
                q -= wv
            elif order(tr) < p:
                q -= wv * g(tr)
        return q

    eqs, labels = [], []
    for t in trees:
        q = cond(t)
        if q != 0:
            eqs.append(q); labels.append(("tree", t))
    if d1:
        for j in range(s):
            if newton:   # bhat' (Ahat + T - I), T = multiplication by t (diagonal c, subdiagonal 1)
                q = sum((b[i] * A[i][j] for i in range(s)), R(0)) + b[j] * c[j] + (b[j + 1] if j + 1 < s else R(0)) - b[j]
            else:
                q = sum((b[i] * A[i][j] for i in range(s)), R(0)) + b[j] * c[j] - b[j]
            if q != 0:
                eqs.append(q); labels.append(("d1", j + 1))
    if stab:
        x = list(one) if pn else ([R(1)] + [R(0)] * (s - 1) if newton else [R(1)] * s)
        fact = 1
        for k in range(1, p + 1):
            fact *= k
            eqs.append(sum((b[i] * x[i] for i in range(s)), R(0)) - R(1) / R(fact)); labels.append(("stab", k))
            x = Aop(x) if pn else [sum((A[i][j] * x[j] for j in range(i)), R(0)) for i in range(s)]
    if rab:
        # rab = list of polynomial factors that must be nonzero (strings in the variable names), w * prod - 1 = 0
        q = V["w"]
        for f in rab:
            q = q * eval(f, {}, V)
        eqs.append(q - R(1)); labels.append(("rab", tuple(rab)))
    return allnames, eqs, R, labels, dict(c=c, A=A, b=b, gfree=gfree)
