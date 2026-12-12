# Checker B: opening conditions on the moments m_2..m_6 of a stage-nine functional N (I-alpha, I-beta,
# II-alpha), derived from the opening data of cgpt/order14-24/README.md Section 3 [Q] with own code.
#
# N is a functional on V_6 = span(t,...,t^6); v_j = N(t^j) at unit opening scale.
#   opening I : F(h) = h'(1) + d h'(0);  opening II: F(h) = h(k) - a h(1), a = k^3(6k^2-15k+10)
#   alpha: N(J h) = lam F(h) for h in V_5;  beta: N((t-x) h) = lam F(h) for h in V_5, N(J^2 q) = 0,
#   q = t^2 (t-1)^2 in opening I.  lam may be 0.  Physical moments m_j = mu c^j v_j (c != 0 the scale).
#
# Output: data/relations_B.json (integer relations among m2..m6, complete in degrees 2..5),
# printed comparison with the author's data/opening_relations.json (path given as argv[1]).
import sys, json, itertools, random
import sympy as sp

t, lam, d, k, x, c, mu = sp.symbols("t lam d k x c mu")
V = sp.symbols("v1:7")  # v1..v6

def N_of(poly):
    """apply N (values V) to a polynomial in t (must have zero constant term)"""
    P = sp.Poly(sp.expand(poly), t)
    assert P.coeff_monomial(1) == 0, poly
    return sp.expand(sum(P.coeff_monomial(t**j) * V[j - 1] for j in range(1, 7)))

def Jint(h):
    return sp.integrate(h, (t, 0, t))

FI = lambda h: sp.diff(h, t).subs(t, 1) + d * sp.diff(h, t).subs(t, 0)
aII = k**3 * (6 * k**2 - 15 * k + 10)
FII = lambda h: h.subs(t, k) - aII * h.subs(t, 1)
basis5 = [t**i for i in range(1, 6)]

def alpha_family(F):
    eqs = [N_of(Jint(h)) - lam * F(h) for h in basis5]
    sol = sp.solve(eqs, V[1:], dict=True)  # v2..v6
    assert len(sol) == 1
    sol = sol[0]
    # the equations do not involve v1
    assert all(sp.expand(e).coeff(V[0]) == 0 for e in eqs)
    return [sp.factor(sol[V[j]]) for j in range(1, 6)]

def Ibeta_family():
    q = t**2 * (t - 1)**2
    J2q = Jint(Jint(q))
    # equation for h = t involves v1 and d (both free): v2 - x v1 = lam(1+d); dropped (v1 and d free)
    e_t = sp.expand(N_of((t - x) * t) - lam * FI(t))
    assert e_t == sp.expand(V[1] - x * V[0] - lam * (1 + d))
    eqs = [N_of((t - x) * h) - lam * FI(h) for h in basis5[1:]] + [N_of(J2q)]
    unk = list(V[1:]) + [lam]
    Mx = sp.Matrix([[sp.expand(e).coeff(u) for u in unk] for e in eqs])
    assert all(sp.expand(e - sum(Mx[i, j] * unk[j] for j in range(6))) == 0 for i, e in enumerate(eqs))
    # 5x6 matrix over Q[x]; rank 5 for every x iff the gcd of the six 5x5 minors is 1
    minors = []
    for j in range(6):
        cols = [i for i in range(6) if i != j]
        minors.append(sp.expand((-1)**j * Mx[:, cols].det()))
    g = 0
    for m in minors:
        g = sp.gcd(g, m)
    print("[X] I-beta: 5x5 minors of the 5x6 system in (v2..v6, lam):", [sp.factor(m) for m in minors])
    print("[X] I-beta: gcd of the 5x5 minors over Q[x] =", g)
    assert g == 1 or (g.is_number and g != 0)
    # kernel vector = signed minors (Cramer); check
    kv = sp.Matrix(minors)
    assert sp.expand(Mx * kv) == sp.zeros(5, 1)
    return [sp.factor(kv[i]) for i in range(5)], sp.factor(kv[5]), Mx

def monomials(deg, wsum):
    out = []
    for e in itertools.product(range(deg + 1), repeat=5):
        if sum(e) == deg and sum((j + 2) * e[j] for j in range(5)) == wsum:
            out.append(e)
    return out

def relations(vfun, params, deg):
    """complete space of relations of given degree, per weight, vanishing on m_j = v_j(params)
    (homogeneity in mu and c is automatic for fixed degree and weight)."""
    rels = []
    for w in range(2 * deg, 6 * deg + 1):
        mons = monomials(deg, w)
        if len(mons) < 2:
            continue
        cols = []
        for e in mons:
            cols.append(sp.Poly(sp.expand(sp.prod([vfun[j]**e[j] for j in range(5)])), *params))
        allm = sorted(set(m for P in cols for m in P.monoms()))
        A = sp.Matrix([[P.coeff_monomial(m) for P in cols] for m in allm])
        for vec in A.nullspace():
            den = sp.ilcm(*[sp.fraction(sp.nsimplify(a))[1] for a in vec])
            iv = [int(a * den) for a in vec]
            gg = 0
            for a in iv:
                gg = sp.igcd(gg, a)
            iv = [a // gg for a in iv]
            rels.append({"degree": deg, "index_sum": w,
                         "terms": [[list(e), a] for e, a in zip(mons, iv) if a != 0]})
    return rels

def rel_eval(r, m):  # m = [m2..m6]
    return sum(a * sp.prod([m[j]**e[j] for j in range(5)]) for e, a in r["terms"])

def rel_eval_mod(r, m, p):
    s = 0
    for e, a in r["terms"]:
        term = a % p
        for j in range(5):
            term = term * pow(m[j], e[j], p) % p
        s = (s + term) % p
    return s

def span_rank(rels, deg):
    """rank of a list of relations of one degree, as vectors over the monomial basis"""
    allm = sorted(set(tuple(e) for r in rels for e, a in r["terms"]))
    idx = {m: i for i, m in enumerate(allm)}
    A = sp.zeros(len(rels), len(allm))
    for i, r in enumerate(rels):
        for e, a in r["terms"]:
            A[i, idx[tuple(e)]] = a
    return A.rank()

if __name__ == "__main__":
    out_path = "data/relations_B.json"
    author = json.load(open(sys.argv[1])) if len(sys.argv) > 1 else None
    vIa = alpha_family(FI)
    vIIa = alpha_family(FII)
    print("I-alpha  v2..v6 =", vIa)
    print("II-alpha v2..v6 =", vIIa)
    # hand formulas: v_j = lam j F(t^{j-1})
    assert all(sp.expand(vIa[j - 2] - lam * j * FI(t**(j - 1))) == 0 for j in range(2, 7))
    assert all(sp.expand(vIIa[j - 2] - lam * j * (k**(j - 1) - aII)) == 0 for j in range(2, 7))
    print("[X] alpha: v_j = lam j F(t^(j-1)), j = 2..6; v1 does not occur in the alpha equations (free)")
    vIb, lamIb, MIb = Ibeta_family()
    print("I-beta kernel (v2..v6) =", vIb, " lam =", lamIb)
    fam = {
        "Ia": ([sp.expand(v.subs(lam, 1)) for v in vIa], [d]),
        "IIa": ([sp.expand(v.subs(lam, 1)) for v in vIIa], [k]),
        "Ib": ([sp.expand(v) for v in vIb], [x]),
    }
    allrels = {}
    for st, (vf, params) in fam.items():
        allrels[st] = []
        for deg in (2, 3, 4, 5):
            R = relations(vf, params, deg)
            allrels[st] += R
            print(f"[X] {st}: degree {deg}: {len(R)} independent relations (complete space)")
    json.dump({**allrels, "note": "checker B; exponent vectors over (m2..m6); complete relation spaces of degrees 2..5 "
               "vanishing on mu c^j v_j(params)"}, open(out_path, "w"), indent=0)
    # necessity check on the full physical family (symbolic, incl. mu, c, lam)
    for st, (vf, params) in fam.items():
        phys = [mu * c**(j + 2) * vf[j] for j in range(5)]
        for r in allrels[st]:
            assert sp.expand(rel_eval(r, phys)) == 0
    print("[X] every relation vanishes identically on mu c^j v_j(params) (lam = 0 included by homogeneity)")
    # comparison with the author
    if author:
        for st in ("Ia", "Ib", "IIa"):
            for deg in (2, 3, 4):
                mine = [r for r in allrels[st] if r["degree"] == deg]
                his = [r for r in author[st] if r["degree"] == deg]
                rm, rh = (span_rank(mine, deg) if mine else 0), (span_rank(his, deg) if his else 0)
                rb = span_rank(mine + his, deg) if (mine or his) else 0
                print(f"compare {st} degree {deg}: mine rank {rm}, author's rank {rh}, joint rank {rb}",
                      "EQUAL SPANS" if rm == rh == rb else "DIFFERENT")
            # author's relations vanish on my family
            vf, params = fam[st]
            phys = [mu * c**(j + 2) * vf[j] for j in range(5)]
            assert all(sp.expand(rel_eval(r, phys)) == 0 for r in author[st])
            print(f"[X] all {len(author[st])} of the author's {st} relations vanish on my {st} family")
    # README Section 3 table identities (a..e = m2..m6) and the two Hankel tests, on my families
    a_, b_, c_, d_, e_ = sp.symbols("M2 M3 M4 M5 M6")
    mon3 = [c_**3, b_*c_*d_, b_**2*e_, a_*d_**2, a_*c_*e_]
    mon4 = [c_**2*d_**2, c_**3*e_, b_*d_**3, b_*c_*d_*e_, b_**2*e_**2, a_*d_**2*e_]
    tab = {"Ib": ([-20, 44, -26, -27, 29], [-87, 125, 116, -188, 32, 2]),
           "IIa": ([-675, 1440, -800, -864, 900], [-4725, 7200, 6480, -11160, 2000, 216])}
    for st, (c3, c4) in tab.items():
        vf, params = fam[st]
        phys = [mu * c**(j + 2) * vf[j] for j in range(5)]
        sub = dict(zip([a_, b_, c_, d_, e_], phys))
        z3 = sp.expand(sum(cf * m for cf, m in zip(c3, mon3)).subs(sub))
        z4 = sp.expand(sum(cf * m for cf, m in zip(c4, mon4)).subs(sub))
        print(f"[X] README Section 3 table, {st}: cubic vanishes on my family: {z3 == 0}; quartic: {z4 == 0}")
        assert z3 == 0 and z4 == 0
    vf, params = fam["IIa"]
    w = [mu * c**(j + 2) * vf[j] / (j + 2) for j in range(5)]
    Hk = sp.Matrix(3, 3, lambda i, j: w[i + j])
    print("[X] II-alpha: Hankel determinant of m_j/j (j = 2..6) vanishes on the family:", sp.expand(Hk.det()) == 0)
    vf, params = fam["Ia"]
    e = [mu * c**(j + 2) * vf[j] / ((j + 2) * (j + 1)) for j in range(1, 5)]
    print("[X] I-alpha: the three 2x2 Hankel minors of m_j/(j(j-1)) (j = 3..6) vanish on the family:",
          all(sp.expand(x) == 0 for x in (e[0]*e[2]-e[1]**2, e[0]*e[3]-e[1]*e[2], e[1]*e[3]-e[2]**2)))
