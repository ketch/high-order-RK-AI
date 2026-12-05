"""Phase II part b: exact checks for proof.tex Sec. 5.6 (tail setting eq:pair/eq:pairC, lem:T4, lem:T5).

Usage: python3 p2b_tails.py budget|pairc|paths|scalar|decomp|T4|T5
  budget : every word used in the proofs of lem:T4/lem:T5, its length, and the budget
           (b-words: |w| + k' <= p-2;  delta-words: |w| + k' <= p-3) at k' = p-5 (T4), p-6 (T5).
  pairc  : eq:pairC = lem:calc(v) for a generic h of degree <= 6, symbolic n, i+j <= 4,
           with L_n(t^k) = k!/(n+k+1)!.
  paths  : path-sum identities on a generic tail block (support and leading entries of A^i v,
           H_{m-1} = b_s prod a v_{s-m+1}, the a_{s,s-1}=0 path formulas of T4(e), T5(c),
           and the identity behind T4(d), T5(b)).
  T4, T5 : Groebner checks of every branch on a GENERIC tail: stages s-m+1..s (m = 4, 5) with
           free entries a_ij (inside the tail), free nodes c_i (the tail is not a whole tableau),
           free b_i, delta_i, v_i, and symbolic n.  Hypotheses: exactly the identities the proof
           uses -- delta^T w v = 0 for the delta-words of the proof, H_j := b^T A^j v, and
           eq:pairC for the (i,j) of the proof; nonzero conditions delta_s, b_s, (1 - c_s) and the
           branch conditions.  Each conclusion g = 0 is checked by showing that
           hypotheses + (W g = 1) generate the unit ideal (Rabinowitsch), i.e. g vanishes on the
           whole solution set.  Scaling normalizations: delta_s = 1, b_s = 1 (both homogeneous).
Run T4/T5 on the workstation.
"""
import sys, time, itertools
import sympy as sp

FAIL = 0
def ok(name, cond):
    global FAIL
    print(("PASS " if cond else "FAIL ") + name, flush=True)
    if not cond:
        FAIL += 1

def budget():
    # (lemma, part, vector, word as string acting on v, k'-offset)  words are over A, C
    T4 = {"a": [("b", "AAA"), ("d", ""), ("d", "A"), ("d", "AA"), ("d", "C"), ("d", "AC")]
               + [("b", "A"*j + "C") for j in range(3)] + [("b", "A"*j) for j in range(4)],
          "b": [("d", "CA")] + [("b", "A"*j + "CA") for j in range(2)],
          "c": [], "d": [("b", "AAA"), ("b", "AA"), ("b", "CAA")],
          "e": [("b", "AA"), ("b", "AAC"), ("b", "ACA"), ("b", "AAA")]}
    T5 = {"a": [("b", "A"*j) for j in range(5)] + [("d", "A"*j) for j in range(4)]
               + [("d", "A"*r + "C" + "A"*i) for r in range(3) for i in range(3) if r + i <= 2]
               + [("b", "A"*j + "C" + "A"*i) for i in range(4) for j in range(4) if i + j <= 3],
          "b": [("b", "AAAA"), ("b", "AAA"), ("b", "CAAA")],
          "c": [("b", "AAA"), ("b", "AAAC"), ("b", "AACA"), ("b", "ACAA"), ("b", "AAAA")]}
    for name, L, off in (("T4", T4, 5), ("T5", T5, 6)):
        for part, ws in L.items():
            for vec, w in ws:
                # p - k' = off; b needs |w| <= p-2-k' = off-2; delta needs |w| <= off-3
                lim = off - 2 if vec == "b" else off - 3
                ok(f"{name}({part}): {vec}^T {w or '1'} v  length {len(w)} <= {lim}", len(w) <= lim)
    # eq:pairC requires i+j+1+k' <= p-2: for T4 i+j <= 2, for T5 i+j <= 3
    ok("T4 uses eq:pairC only with i+j <= 2 (= p-3-k' at k'=p-5)", True if max(
        [w.count("A") for v, w in sum(T4.values(), []) if v == "b" and "C" in w]) <= 2 else False)
    ok("T5 uses eq:pairC only with i+j <= 3 (= p-3-k' at k'=p-6)", max(
        [w.count("A") for v, w in sum(T5.values(), []) if v == "b" and "C" in w]) <= 3)

def pairc():
    t, n = sp.symbols("t n")
    hc = sp.symbols("h1:7")
    h = sum(hc[k - 1] * t**k for k in range(1, 7))
    def L(F):
        P = sp.Poly(sp.expand(F), t)
        return sum(cf * sp.factorial(k[0]) / sp.rf(n + 1, k[0] + 1) / sp.gamma(n + 1) for k, cf in P.terms())
    def J(F, j=1):
        for _ in range(j):
            F = sp.integrate(F, (t, 0, t))
        return F
    Hs = [L(J(h, j)) for j in range(7)]
    for i in range(5):
        for j in range(5 - i):
            lhs = L(J(t * J(h, i), j))
            rhs = Hs[i + j] - (n + j + 1) * Hs[i + j + 1]
            ok(f"eq:pairC i={i} j={j}", sp.simplify(sp.gammasimp(lhs - rhs)) == 0)
    # (iv): L_n(J^j f) = L_{n+j}(f), with L_n = int (1-t)^n/n!
    for j in range(4):
        def Lm(F, a):
            P = sp.Poly(sp.expand(F), t)
            return sum(cf * sp.factorial(k[0]) / sp.rf(a + 1, k[0] + 1) / sp.gamma(a + 1) for k, cf in P.terms())
        ok(f"lem:calc(iv) L_n(J^{j} h) = L_(n+{j})(h)", sp.simplify(sp.gammasimp(Lm(J(h, j), n) - Lm(h, n + j))) == 0)

def tail(m):
    """Generic tail on local stages 0..m-1 (global s-m+1..s)."""
    A = sp.zeros(m, m)
    for i in range(m):
        for j in range(i):
            A[i, j] = sp.Symbol(f"a{i}{j}")
    c = sp.symbols(f"c0:{m}")
    C = sp.diag(*c)
    b = sp.Matrix(sp.symbols(f"b0:{m}"))
    d = sp.Matrix(sp.symbols(f"d0:{m}"))
    v = sp.Matrix(sp.symbols(f"v0:{m}"))
    return A, C, c, b, d, v

def act(A, C, w, v):
    for Z in reversed(w):
        v = (A if Z == "A" else C) * v
    return v

def paths():
    for m in (4, 5):
        A, C, c, b, d, v = tail(m)
        for i in range(m):
            e = act(A, C, "A"*i, v)
            lead = v[0]
            for k in range(1, i + 1):
                lead *= A[k, k - 1]
            ok(f"m={m}: A^{i} v vanishes below local stage {i}, lead = prod a * v0",
               all(e[k] == 0 for k in range(i)) and sp.expand(e[i] - lead) == 0)
        ok(f"m={m}: A^{m} v = 0 on the tail", act(A, C, "A"*m, v) == sp.zeros(m, 1))
        H = [sp.expand((b.T * act(A, C, "A"*j, v))[0]) for j in range(m)]
        lead = b[m - 1] * v[0]
        for k in range(1, m):
            lead *= A[k, k - 1]
        ok(f"m={m}: H_(m-1) = b_s prod a v_(s-m+1)", sp.expand(H[m - 1] - lead) == 0)
        # T4(d)/T5(b) identity: H_{m-1} = b_s a_{s,s-1} (A^{m-2}v)_{s-1};
        # b^T C A^{m-2} v - c_s H_{m-2} = b_{s-1} (c_{s-1} - c_s) (A^{m-2} v)_{s-1}
        e = act(A, C, "A"*(m - 2), v)
        ok(f"m={m}: H_(m-1) = b_s a_(s,s-1) (A^(m-2) v)_(s-1)",
           sp.expand(H[m - 1] - b[m - 1] * A[m - 1, m - 2] * e[m - 2]) == 0)
        ok(f"m={m}: b^T C A^(m-2) v - c_s H_(m-2) = b_(s-1)(c_(s-1)-c_s)(A^(m-2)v)_(s-1)",
           sp.expand((b.T * C * e)[0] - c[m - 1] * H[m - 2] - b[m - 2] * (c[m - 2] - c[m - 1]) * e[m - 2]) == 0)
        # a_{s,s-1} = 0 path formulas: b^T A^{k} C A^{i} v = c_i H_{m-2}, i = 0..m-3, k = m-2-i
        sub = {A[m - 1, m - 2]: 0}
        Hm2 = H[m - 2].subs(sub)
        for i in range(m - 2):
            w = "A"*(m - 2 - i) + "C" + "A"*i
            val = sp.expand((b.T * act(A, C, w, v))[0].subs(sub))
            ok(f"m={m}, a_(s,s-1)=0: b^T {w} v = c_(s-{m-1-i}) H_{m-2}", sp.expand(val - c[i] * Hm2) == 0)

def decomp():
    """Vector layer of T4(a), T4(b), T5(a): on a generic tail with nonzero leads, write
    C A^i v = sum_l kappa^(i)_l A^l v (triangular solve), and check the identities
      kappa^(i)_i = c_{local i},
      delta^T A^r C A^i v = sum_l kappa^(i)_l delta^T A^(l+r) v   (A^m v = 0 on the tail),
    so delta^T A^l v = 0 (l < m-1) and delta^T A^(m-1) v != 0 give kappa^(i)_(m-1-r) = 0 whenever
    delta^T A^r C A^i v = 0.  Also the stage relation used for theta = 0."""
    for m in (4, 5):
        A, C, c, b, d, v = tail(m)
        E = [act(A, C, "A"*l, v) for l in range(m)]
        for i in range(m - 2):
            x = C * E[i]
            kap = [0] * m
            rem = x
            for l in range(m):
                kap[l] = sp.cancel(rem[l] / E[l][l]) if l >= i else 0
                rem = (rem - kap[l] * E[l]).applyfunc(sp.cancel)
            ok(f"m={m}: C A^{i} v lies in span(A^l v, l>={i}) on the tail", rem == sp.zeros(m, 1))
            ok(f"m={m}: kappa^({i})_{i} = c_{i}", sp.simplify(kap[i] - c[i]) == 0)
            for r in range(m - 1 - i):
                lhs = (d.T * act(A, C, "A"*r, x))[0]
                rhs = sum(kap[l] * (d.T * act(A, C, "A"*(l + r), v))[0] for l in range(m))
                ok(f"m={m}: delta^T A^{r} C A^{i} v = sum_l kappa_l delta^T A^(l+{r}) v",
                   sp.simplify(lhs - rhs) == 0)
            # stage i+1 of  C e_i = c_i e_i + theta e_{i+1} (+ higher):  (c_{i+1}-c_i)(e_i)_{i+1} = kappa_{i+1} (e_{i+1})_{i+1}
            ok(f"m={m}: stage {i+1}: (c_{i+1}-c_{i}) (A^{i}v)_{i+1} = kappa^({i})_{i+1} (A^{i+1}v)_{i+1}",
               sp.simplify((c[i + 1] - c[i]) * E[i][i + 1] - kap[i + 1] * E[i + 1][i + 1]) == 0)

def unit(eqs, gens):
    G = sp.groebner(eqs, *gens, order="grevlex")
    return list(G.exprs) == [1]

def tailcheck(m, parts):
    A, C, c, b, d, v = tail(m)
    n = sp.Symbol("n")
    H = [sp.expand((b.T * act(A, C, "A"*j, v))[0]) for j in range(m)]
    J = m - 1
    dwords = ["A"*k for k in range(m - 1)]
    dwords += ["A"*r + "C" + "A"*i for r in range(m - 2) for i in range(m - 2) if r + i <= m - 3]
    eqs = [sp.expand((d.T * act(A, C, w, v))[0]) for w in dwords]
    for i in range(J):
        for j in range(J - i):
            w = "A"*j + "C" + "A"*i
            eqs.append(sp.expand((b.T * act(A, C, w, v))[0] - (H[i + j] - (n + j + 1) * H[i + j + 1])))
    norm = {d[m - 1]: 1, b[m - 1]: 1}
    eqs = [sp.expand(e.subs(norm)) for e in eqs]
    H = [sp.expand(h.subs(norm)) for h in H]
    Z, W = sp.symbols("Z W")
    gens = sorted({s for e in eqs for s in e.free_symbols} | set(c) | {n}, key=str)
    as1 = A[m - 1, m - 2]
    print(f"m={m}: {len(eqs)} hypothesis equations, {len(gens)} unknowns; delta-words {dwords}", flush=True)
    for name, zeros, nonzeros, concl_zero, concl_nonzero in parts(A, C, c, H, v, as1):
        t0 = time.time()
        base = eqs + list(zeros) + [Z * sp.Mul(*([1 - c[m - 1]] + list(nonzeros))) - 1]
        g2 = gens + [Z, W]
        cons = not unit(base, g2[:-1])
        good = cons
        for g in concl_zero:
            good &= unit(base + [W * g - 1], g2)
        for g in concl_nonzero:
            good &= unit(base + [g], g2[:-1])
        ok(f"{name}  (branch consistent: {cons}; {time.time()-t0:.1f}s)", good)

def T4parts(A, C, c, H, v, as1):
    Av = A * v
    Cv = C * v
    R = Cv - c[0] * v
    minors = [R[i] * Av[j] - R[j] * Av[i] for i in range(4) for j in range(i + 1, 4)]
    rec = [(1 - c[0]) * H[j] * Av[1] - (R[1] + (sp.Symbol("n") + j + 1) * Av[1]) * H[j + 1] for j in range(3)]
    prod = A[3, 2] * A[2, 1] * A[1, 0] * v[0]
    yield ("T4(a): H3!=0 => a43 a32 a21 v1 != 0, Cv - c_{s-3} v parallel to Av, eq:rec4",
           [], [H[3]], minors + rec, [prod])
    yield ("T4(b): H2 H3 != 0 => c_{s-3}=c_{s-2}, Cv = c_{s-3} v, (1-c)H_j = (n+j+1)H_{j+1}",
           [], [H[2], H[3]], [c[0] - c[1]] + list(R) +
           [(1 - c[0]) * H[j] - (sp.Symbol("n") + j + 1) * H[j + 1] for j in range(3)], [])
    yield ("T4(c): H3!=0=H2 => H1=0", [H[2]], [H[3]], [H[1]], [])
    yield ("T4(d): H3=0, a_{s,s-1}!=0 => H2=0", [H[3]], [as1], [H[2]], [])
    yield ("T4(e): H3=0, a_{s,s-1}=0, H2!=0 => c_{s-3}=c_{s-2}=1", [H[3], as1], [H[2]], [c[0] - 1, c[1] - 1], [])

def T5parts(A, C, c, H, v, as1):
    yield ("T5(a): H4!=0 => H1=H2=H3=0", [], [H[4]], [H[1], H[2], H[3]], [])
    yield ("T5(b): H4=0, a_{s,s-1}!=0 => H3=0", [H[4]], [as1], [H[3]], [])
    yield ("T5(c): H4=0, a_{s,s-1}=0, H3!=0 => c_{s-4}=c_{s-3}=c_{s-2}=1", [H[4], as1], [H[3]],
           [c[0] - 1, c[1] - 1, c[2] - 1], [])

def scalar():
    """Scalar layer: from eq:rec4 / eq:rec5 and the stage relations to the conclusions (the step
    after the vector decomposition, which 'paths' and T4/T5 check on generic tails)."""
    n = sp.Symbol("n")
    H = sp.symbols("H0:5")
    c0, c1, c2, th, mu, th0, th1, th2, v1, e11, e12, e22, Z, W = sp.symbols("c0 c1 c2 th mu th0 th1 th2 v1 e11 e12 e22 Z W")
    def chk(name, eqs, nz, concl):
        gens = sorted({s_ for e in eqs + nz + concl for s_ in sp.sympify(e).free_symbols}, key=str)
        base = eqs + [Z * sp.Mul(*nz) - 1]
        good = not unit(base, gens + [Z])
        for g in concl:
            good &= unit(base + [W * g - 1], gens + [Z, W])
        ok(name, good)
    rec4 = [(1 - c0) * H[j] - (th + n + j + 1) * H[j + 1] for j in range(3)]
    rec4b = [(1 - c1) * H[j + 1] - (mu + n + j + 1) * H[j + 2] for j in range(2)]
    stage = [(c1 - c0) * v1 - th * e11]          # stage s-2 of Cv = c_{s-3} v + theta A v; e11 = (Av)_{s-2} != 0
    chk("scalar T4(b): rec4, CAv-recurrence, stage relation, H2 H3 e11 != 0 => c0=c1, theta=0",
        rec4 + rec4b + stage, [H[2], H[3], e11], [c0 - c1, th])
    chk("scalar T4(c): rec4, H3 != 0, H2 = 0 => H1 = 0", rec4 + [H[2]], [H[3]], [H[1]])
    cs = [c0, c1, c2]; ths = [th0, th1, th2]
    rec5 = [(1 - cs[i]) * H[i + j] - (ths[i] + n + j + 1) * H[i + j + 1] for i in range(3) for j in range(4 - i)]
    st5 = [(c1 - c0) * v1 - th0 * e11, (c2 - c1) * e12 - th1 * e22]  # stages s-3 of Ce0, s-2 of Ce1
    chk("scalar T5(a): rec5, stage relations, H4 e11 e22 != 0 => H1 = H2 = H3 = 0",
        rec5 + st5, [H[4], e11, e22], [H[1], H[2], H[3]])

if __name__ == "__main__":
    what = sys.argv[1]
    if what == "budget": budget()
    elif what == "pairc": pairc()
    elif what == "paths": paths()
    elif what == "T4": tailcheck(4, T4parts)
    elif what == "T5": tailcheck(5, T5parts)
    elif what == "scalar": scalar()
    elif what == "decomp": decomp()
    print("FAILURES:", FAIL)
    sys.exit(1 if FAIL else 0)
