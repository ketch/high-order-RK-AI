# Checker B (o14_bb_inputs_b), item 1: exact recomputation of guard loci of the I-beta / II-alpha source.
#
# usage: julia guards.jl STATE PART
#   PART = sym     : factor (over Q) every denominator / guard polynomial of the generic source chart in (a, D)
#          vert    : the vertical a = 5/2 (I-beta) or a = 2 (II-alpha): all candidates, exact reflected trace
#          zeroD   : normalized double node D = 0: all candidates, exact reflected trace
#          zeroT   : normalized simple node T = 0 (D != 0): all candidates, exact reflected trace
# A candidate is a point satisfying the local rows j = 0..6 (row 0, row 1 = the two scale equations) with c != 0.
# At a physical source the four rows f, v, Jf, Jv have rank four, H is invertible (README Section 9) and the
# reflected trace tau vanishes (README Section 9, "The opposite scalar identity").  A candidate at which, for some
# pivot choice, Delta * det H is nonzero and tau is nonzero is therefore not a physical source.
#
# Candidates over a base field K (a number field) and a scale polynomial g(c) over K: we work in the algebra
# A = K[c]/(g) (g squarefree, c = 0 removed) with the division-free trace of src_own.jl; "nonzero at every root of
# g" is certified by gcd(lift(x), g) = 1 over K.
include(joinpath(@__DIR__, "src_own.jl"))

st = ARGS[1]; part = ARGS[2]
Qa, qa = polynomial_ring(QQ, "a")

function high_symbolic(st, a)
    if st == "IIa"
        A = a^3 * (6a^2 - 15a + 10)
        return [j * (a^(j - 1) - A) for j in 2:6]
    else
        P = [one(a)]; W = [zero(a)]
        for j in 2:5
            push!(P, a * P[end]); push!(W, a * W[end] + j)
        end
        L(v) = 2v[5] - 6v[4] + 5v[3]
        return [P[k] * L(W) - W[k] * L(P) for k in 1:5]
    end
end
openguard = st == "Ib" ? qa * (qa - 1) * (2qa^2 - 6qa + 5) : qa * (qa - 1) * (6qa^2 - 15qa + 10)
println("opening guard (quoted exclusions, bb/README): ", factor(openguard))
const PIVOTS = [[1, 2, 3, 4], [1, 2, 3, 5], [1, 2, 4, 5], [1, 3, 4, 5], [2, 3, 4, 5], [1, 2, 3, 6], [1, 2, 4, 6], [1, 3, 4, 6],
                [2, 3, 4, 6], [1, 2, 5, 6], [1, 3, 5, 6], [2, 3, 5, 6], [1, 4, 5, 6], [2, 4, 5, 6], [3, 4, 5, 6]]
const MD = moment_data()

# P(c), Q(c) as coefficient vectors (rows 0 and 1), from n_0..n_6, D, T, s, beta
function scale_vectors(n, Dv, Tv, s, be)
    _, _, w0, wJ, wf1 = MD
    E = parent(Dv)
    Pc = [zero(E) for _ in 0:6]; Qc = [zero(E) for _ in 0:7]
    Pc[1] = -n[0]
    for j in 1:6
        Pc[j+1] += cq(Dv, w0[j]) * n[j]
    end
    kap = cq(Dv, QQ(1, 56))
    for j in 1:6
        Jj = cq(Dv, wJ[j]) * n[j]; Fj = cq(Dv, wf1[j]) * n[j]
        Qc[j+2] += Dv * Tv * Jj
        Qc[j+1] += Dv * kap * Fj
        Qc[j+2] -= Dv * Tv * kap * Fj
    end
    Qc[1] += Dv * (s - 2) * n[0] - 2 * Tv * n[0] - (2 * (s - 3) + be) * n[1]
    Pc, Qc
end

# candidates: base field K, data n[1..6], D, T, s, beta in K, n0 either given in K or :row0 (n_0 = sum w0_j c^j n_j);
# g in K[c]: polynomial whose roots are the candidate scales
function test_candidates(n, Dv, Tv, s, be, n0, g; label = "")
    K = parent(Dv)
    Kc = parent(g); c = gen(Kc)
    while !iszero(g) && iszero(coeff(g, 0)) && degree(g) > 0
        g = divexact(g, c)                       # c = 0 is excluded (physical scale nonzero)
    end
    g = divexact(g, gcd(g, derivative(g)))       # squarefree
    if degree(g) <= 0
        println("   $label: no nonzero scale"); return
    end
    A, pr = residue_ring(Kc, g)
    cA = pr(c)
    nA = Dict(j => A(n[j]) for j in 1:6)
    nA[0] = n0 === :row0 ? sum(cq(cA, MD[3][j]) * cA^j * nA[j] for j in 1:6) : A(n0)
    DA, TA, sA, bA = A(Dv), A(Tv), A(s), A(be)
    Pv, Qv = scale_vectors(nA, DA, TA, sA, bA)
    rows01 = iszero(sum(Pv[k+1] * cA^k for k in 0:6)) && iszero(sum(Qv[k+1] * cA^k for k in 0:7))
    rows = all(j -> iszero(j * (j - 1) * DA * TA * nA[j-2] + j * (DA * sA - (j + 1) * (DA + TA)) * nA[j-1] + ((j + 1) * (j + 2 - sA) - bA) * nA[j]), 2:6)
    Mi = MD[2]
    f = zpoly(A)
    for i in 1:6
        f[i+1] = sum(cq(cA, Mi[i, j]) * cA^j * nA[j] for j in 1:6)
    end
    z = 1 - cA * TA; y = 1 - cA * DA
    v = Dop_h(z, one(A), f)
    u = padd(v, pscal(sA, f))
    loc = all(iszero, psub(padd(Dop_h(y, one(A), u), u), pscal(bA, f)))
    # remaining roots: those not yet certified
    rem_g = g; statuses = String[]
    for pc in PIVOTS
        degree(rem_g) <= 0 && break
        fr = Tuple(k for k in 1:6 if !(k in pc))
        tr = trace_h(f, v, pc, fr)
        good = gcd(rem_g, lift(tr.Delta) * lift(tr.d))      # roots where this pivot is NOT usable share factors here
        usable = divexact(rem_g, good)                        # roots where Delta * det H != 0
        degree(usable) <= 0 && continue
        all(iszero, tr.memb) || push!(statuses, "membership fails somewhere")
        tz = gcd(usable, lift(tr.taun))
        push!(statuses, "pivot $(pc): $(degree(usable)) roots usable, tau = 0 at $(degree(tz)) of them")
        rem_g = good
    end
    println("   $label: scale polynomial degree $(degree(g)); rows 0-6 hold: $(rows01 && rows); local identity: $loc; ",
            join(statuses, "; "), degree(rem_g) > 0 ? "; $(degree(rem_g)) roots with rank < 4 or det H = 0 for every pivot (not physical)" : "")
end

base_field(phi, name) = degree(phi) == 1 ? (QQ, -coeff(phi, 0) // coeff(phi, 1)) : number_field(phi, name; cached = false)

if part == "sym"
    S, (a, D) = polynomial_ring(QQ, ["a", "D"])
    Fr = fraction_field(S)
    hv = [Fr(evaluate(h, a)) for h in high_symbolic(st, qa)]
    src = source_ratfun(st, nothing, Fr, D; hv = hv)
    show_f(p) = length(string(p)) > 70 ? "bidegree " * string((degree(p, 1), degree(p, 2))) : string(p)
    for (nm, g) in [("T numerator", numerator(src.T)), ("T denominator", denominator(src.T)),
                    ("s denominator", denominator(src.s)), ("beta denominator", denominator(src.be)),
                    ("n_1 denominator", denominator(src.n[1])), ("n_0 denominator", denominator(src.n[0])),
                    ("P clearing factor", src.lP), ("Q clearing factor", src.lQ),
                    ("lc_c P", src.P[end]), ("lc_c Q", src.Q[end])]
        fac = factor(g)
        println(nm, ": const ", unit(fac), " * ", join(["(" * show_f(p) * ")^$e" for (p, e) in fac], " * "))
    end
elseif part == "vert"
    a0 = st == "Ib" ? QQ(5, 2) : QQ(2)
    R, Dx = polynomial_ring(QQ, "D")
    src = source_ratfun(st, a0, R, Dx)
    Pt = copy(src.P); Qt = copy(src.Q)
    while iszero(Pt[end]); pop!(Pt); end
    while iszero(Qt[end]); pop!(Qt); end
    println("vertical a = $a0: actual scale degrees ", length(Pt) - 1, ", ", length(Qt) - 1)
    Rc, cc = polynomial_ring(R, "c")
    res = resultant(Rc(Pt), Rc(Qt))
    println("Res_c degree in D: ", degree(res))
    guardD = Dx * numerator(src.T) * denominator(src.T) * denominator(src.s) * denominator(src.be) * src.lP * src.lQ
    println("chart guard on the vertical: ", factor(guardD))
    for (phi, e) in factor(res)
        isg = iszero(rem(guardD, phi))
        println("factor of degree ", degree(phi), ", multiplicity ", e, isg ? ": divides the chart guard (handled by the zero-node / rank analyses)" : "")
        isg && continue
        K, Dv = base_field(phi, "D")
        ev(x) = evaluate(numerator(x), Dv) * inv(evaluate(denominator(x), Dv))
        Tv = ev(src.T); s = ev(src.s); be = ev(src.be)
        n = Dict(j => ev(src.n[j]) for j in 0:6)
        Kc, c = polynomial_ring(K, "c")
        Pv, Qv = scale_vectors(n, Dv, Tv, s, be)
        g = gcd(Kc(Pv), Kc(Qv))
        test_candidates(n, Dv, Tv, s, be, n[0], g; label = "vertical, D-base degree $(degree(phi))")
    end
elseif part == "zeroD" || part == "zeroT"
    hs = high_symbolic(st, qa)          # n_2..n_6
    nn(j) = hs[j-1]
    if part == "zeroD"
        # rows j = 3..6 with D = 0 in the columns (T, s, beta, 1)
        M = matrix(Qa, 4, 4, vcat([[-j * (j + 1) * nn(j - 1), -(j + 1) * nn(j), -nn(j), (j + 1) * (j + 2) * nn(j)] for j in 3:6]...))
        eqs = [det(M)]
        println("D = 0: determinant of rows 3..6: ", factor(eqs[1]))
    else
        # rows j = 3..6 with T = 0 in the columns (D, R = D s, s, beta, 1)
        M = matrix(Qa, 4, 5, vcat([[-j * (j + 1) * nn(j - 1), j * nn(j - 1), -(j + 1) * nn(j), -nn(j), (j + 1) * (j + 2) * nn(j)] for j in 3:6]...))
        v = [(-1)^(k + 1) * det(M[:, [i for i in 1:5 if i != k]]) for k in 1:5]
        eqs = [v[2] * v[5] - v[1] * v[3], reduce(gcd, v)]
        println("T = 0: R*1 - D*s on the cofactor line: ", factor(eqs[1]), "; gcd of the cofactors: ", factor(eqs[2]))
    end
    bases = unique(vcat([[phi for (phi, e) in factor(q) if degree(phi) > 0 && isone(gcd(openguard, phi))] for q in eqs if !iszero(q)]...))
    println("bases off the opening guard: degrees ", degree.(bases))
    for phi in bases
        K, al = base_field(phi, "a")
        n = Dict{Int,Any}(j => evaluate(nn(j), al) for j in 2:6)
        Mk = matrix(K, [evaluate(M[i, j], al) for i in 1:nrows(M), j in 1:ncols(M)])
        rk = rank(Mk)
        Kc, c = polynomial_ring(K, "c")
        lbl = "base of degree $(degree(phi))"
        if part == "zeroD"
            if rk != 3
                println("   $lbl: rank $rk of the 4x4 matrix: not treated here"); continue
            end
            Nk = nullspace(Mk)[2]
            iszero(Nk[4, 1]) && (println("   $lbl: no affine solution"); continue)
            Tv, s, be = Nk[1, 1] // Nk[4, 1], Nk[2, 1] // Nk[4, 1], Nk[3, 1] // Nk[4, 1]
            Dv = zero(K)
            iszero(Tv) && (println("   $lbl: T = 0 as well: not treated here"); continue)
            n[1] = (12 - 3s - be) * n[2] // (6Tv)              # row 2 with D = 0
            n0 = -(2 * (s - 3) + be) * n[1] // (2Tv)            # row 1 with D = 0
            n[0] = n0
            Pv, Qv = scale_vectors(n, Dv, Tv, s, be)
            all(iszero, Qv) || error("row 1 not identically satisfied")
            test_candidates(n, Dv, Tv, s, be, n0, Kc(Pv); label = lbl)
        else
            if rk != 4
                println("   $lbl: rank $rk < 4 of the 4x5 matrix: not treated here"); continue
            end
            Nk = nullspace(Mk)[2]
            iszero(Nk[5, 1]) && (println("   $lbl: no affine solution"); continue)
            Dv, Rv, s, be = [Nk[i, 1] // Nk[5, 1] for i in 1:4]
            Rv == Dv * s || (println("   $lbl: R != D s (no solution on this base)"); continue)
            iszero(Dv) && (println("   $lbl: D = 0 as well: not treated here"); continue)
            Tv = zero(K)
            iszero(s - 3) && (println("   $lbl: s = 3: not treated here"); continue)
            n[1] = -(12 - 3s - be) * n[2] // (2 * Dv * (s - 3))   # row 2 with T = 0
            n[0] = zero(K)
            Pv, Qv = scale_vectors(n, Dv, Tv, s, be)        # n_0 = 0 here; restore n_0 = sum w0_j c^j n_j below
            g = Kc(Qv) + Dv * (s - 2) * Kc(Pv)
            test_candidates(n, Dv, Tv, s, be, :row0, g; label = lbl)
        end
    end
end

if part == "sing"
    # rank <= 2 of the augmented 3x4 system of rows 4, 5, 6 in (T, s, beta | 1), with D != 0 (README "At rank at most two")
    hs = high_symbolic(st, qa)
    nn(j) = hs[j-1]
    QaD, Dy = polynomial_ring(Qa, "D")
    Maug = Matrix{typeof(Dy)}(undef, 3, 4)
    for (r, j) in enumerate(4:6)
        Maug[r, 1] = j * (j - 1) * Dy * nn(j - 2) - j * (j + 1) * nn(j - 1)
        Maug[r, 2] = j * Dy * nn(j - 1) - (j + 1) * nn(j)
        Maug[r, 3] = QaD(-nn(j))
        Maug[r, 4] = -(j * (j + 1) * Dy * nn(j - 1) - (j + 1) * (j + 2) * nn(j))   # move the constant to the left: M x + Maug[:,4] = 0
    end
    d3m(S) = S[1, 1] * (S[2, 2] * S[3, 3] - S[2, 3] * S[3, 2]) - S[1, 2] * (S[2, 1] * S[3, 3] - S[2, 3] * S[3, 1]) +
             S[1, 3] * (S[2, 1] * S[3, 2] - S[2, 2] * S[3, 1])
    minors = [d3m(Maug[:, [c for c in 1:4 if c != k]]) for k in 1:4]
    println("rank <= 2: D-degrees of the four 3x3 minors ", degree.(minors))
    # common content of the minors (as polynomials in D over Q[a])
    cont = reduce(gcd, [content(m) for m in minors if !iszero(m)])
    println("common content in a of the minors: ", factor(cont))
    nz = [m for m in minors if !iszero(m)]
    pairs = [resultant(nz[i], nz[j]) for i in 1:length(nz) for j in i+1:length(nz)]
    g = reduce(gcd, [r for r in pairs if !iszero(r)])
    println("gcd of the pairwise D-resultants: ", factor(g))
    bases = [phi for (phi, e) in factor(g * cont) if degree(phi) > 0 && isone(gcd(openguard, phi))]
    println("bases off the opening guard: degrees ", degree.(bases))
    for phi in bases
        K, al = base_field(phi, "a")
        KD, x = polynomial_ring(K, "D")
        ms = [map_coefficients(q -> evaluate(q, al), m; parent = KD) for m in minors]
        h = reduce(gcd, ms)
        while degree(h) > 0 && iszero(coeff(h, 0))
            h = divexact(h, x)                      # D = 0 is treated by the zero-node analysis
        end
        println("   base degree $(degree(phi)): common D-gcd degree ", degree(h))
        degree(h) <= 0 && continue
        degree(h) == 1 || (println("   common D polynomial of degree > 1: not treated here"); continue)
        D0 = -coeff(h, 0) // coeff(h, 1)
        Mk = matrix(K, [evaluate(map_coefficients(q -> evaluate(q, al), Maug[i, j]; parent = KD), D0) for i in 1:3, j in 1:4])
        rk = rank(Mk[:, 1:3]); rka = rank(Mk)
        println("   rank of the coefficient part ", rk, ", augmented ", rka)
        rka == 2 && rk == 2 || (println("   not rank exactly two: not treated here"); continue)
        N = nullspace(Mk)[2]                         # 4 x 2, vectors (T, s, beta, h) with M x + h * const = 0
        v1 = [N[i, 1] for i in 1:4]; v2 = [N[i, 2] for i in 1:4]
        if iszero(v1[4]); v1, v2 = v2, v1; end
        iszero(v1[4]) && (println("   no affine solution"); continue)
        v1 = v1 .// v1[4]; v2 = v2 .- v2[4] .* v1     # v1 affine, v2 direction (last coordinate 0)
        # one-parameter family x(w) = v1 + w v2; rows 3, 2 give n_1, n_0 (D T != 0)
        Kw, w = polynomial_ring(K, "w")
        Fw = fraction_field(Kw)
        Tw = Fw(v1[1] + w * v2[1]); sw = Fw(v1[2] + w * v2[2]); bw = Fw(v1[3] + w * v2[3]); Dw = Fw(D0)
        n = Dict{Int,Any}(j => Fw(evaluate(nn(j), al)) for j in 2:6)
        for j in 3:-1:2
            rest = j * (Dw * sw - (j + 1) * (Dw + Tw)) * n[j-1] + ((j + 1) * (j + 2 - sw) - bw) * n[j]
            n[j-2] = -rest // (j * (j - 1) * Dw * Tw)
        end
        all(j -> iszero(j * (j - 1) * Dw * Tw * n[j-2] + j * (Dw * sw - (j + 1) * (Dw + Tw)) * n[j-1] + ((j + 1) * (j + 2 - sw) - bw) * n[j]), 2:6) ||
            error("rows fail on the line")
        Pv, Qv = scale_vectors(n, Dw, Tw, sw, bw)
        lP = reduce(lcm, [denominator(q) for q in Pv]); lQ = reduce(lcm, [denominator(q) for q in Qv])
        Pn = [numerator(q * lP) for q in Pv]; Qn = [numerator(q * lQ) for q in Qv]
        Kwc, cc = polynomial_ring(Kw, "c")
        rw = resultant(Kwc(Pn), Kwc(Qn))
        Tnum = numerator(Tw)
        # remove the factors where T = 0 (zero-node analysis) or where a clearing factor vanishes
        guard = Tnum * lP * lQ
        r0 = rw
        while degree(gcd(r0, guard)) > 0
            r0 = divexact(r0, gcd(r0, guard))
        end
        r0 = divexact(r0, gcd(r0, derivative(r0)))
        println("   scale resultant in w: degree ", degree(rw), "; after removing T = 0 and clearing factors, squarefree part of degree ", degree(r0))
        degree(r0) <= 0 && continue
        # candidates: algebra B = K[w]/(r0); common scale c from the first subresultant (formal degrees 6, 7)
        B, prB = residue_ring(Kw, r0)
        PB = [prB(q) for q in Pn]; QB = [prB(q) for q in Qn]
        S10, S11 = first_subresultant(PB, QB, B)
        g11 = gcd(lift(S11), r0)
        println("   roots with S11 = 0 (scale gcd not linear or degree drop): ", degree(g11))
        degree(g11) == 0 || (println("   not treated here"); continue)
        c = -S10 * inv(S11)
        gz = gcd(lift(c), r0)
        println("   roots with c = 0: ", degree(gz))
        rr = degree(gz) > 0 ? divexact(r0, gz) : r0
        degree(rr) <= 0 && continue
        B2, pr2 = residue_ring(Kw, rr)
        toB2(z) = pr2(lift(z))
        cB = toB2(c)
        PB2 = [pr2(q) for q in Pn]; QB2 = [pr2(q) for q in Qn]
        println("   P(c) = Q(c) = 0 on all roots: ", iszero(sum(PB2[k+1] * cB^k for k in 0:6)) && iszero(sum(QB2[k+1] * cB^k for k in 0:7)))
        ev(z) = pr2(numerator(z)) * inv(pr2(denominator(z)))
        nB = Dict(j => ev(n[j]) for j in 0:6)
        # reuse test_candidates logic directly on the algebra B2 (scale already fixed): build f, v and the trace
        Mi = MD[2]
        f = zpoly(B2)
        for i in 1:6
            f[i+1] = sum(cq(cB, Mi[i, j]) * cB^j * nB[j] for j in 1:6)
        end
        TB = ev(Tw); sB = ev(sw); bB = ev(bw); DB = B2(D0)
        z = 1 - cB * TB; y = 1 - cB * DB
        v = Dop_h(z, one(B2), f)
        u = padd(v, pscal(sB, f))
        loc = all(iszero, psub(padd(Dop_h(y, one(B2), u), u), pscal(bB, f)))
        remg = rr; sts = String[]
        for pc in PIVOTS
            degree(remg) <= 0 && break
            fr = Tuple(k for k in 1:6 if !(k in pc))
            tr = trace_h(f, v, pc, fr)
            bad = gcd(remg, lift(tr.Delta) * lift(tr.d))
            usable = divexact(remg, bad)
            degree(usable) <= 0 && continue
            all(iszero, tr.memb) || push!(sts, "membership fails somewhere")
            tz = gcd(usable, lift(tr.taun))
            push!(sts, "pivot $(pc): $(degree(usable)) roots usable, tau = 0 at $(degree(tz)) of them")
            remg = bad
        end
        println("   local identity: $loc; ", join(sts, "; "), degree(remg) > 0 ? "; $(degree(remg)) roots with rank < 4 or det H = 0" : "")
    end
end
