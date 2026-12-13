# Exclusion of a curve component C(a,b) = 0 of a chart (shape f*(a,b) known there), modulo a prime p.
#
#   julia curve_run.jl spec.json p [elims]
#
# spec.json: {"name":..., "fstar": [5 term lists], "curve": term list, "swap": bool}
# 1. Eliminants P_k(a) (k = P1/P2 with pivot rows 7 and 1), as polynomials over F_p:
#      P_k(a0) = lc_b C(a0)^(d_k delta_b) * prod_{roots beta of C(a0,.)} R_k(f*(a0, beta)),
#    i.e. the formal resultant Res_b(C, R_k(f*(a,b))), interpolated through D_k + 1 values, where
#    D_k = d_k (n_b delta_a + delta_b m_a) is a proven degree bound (d_k = degree of R_k in f*).
# 2. G = gcd of the P_k. Every characteristic-zero solution on C has its a-coordinate integral at p with residue a
#    root of G, unless no P_k reaches its formal degree (then a = oo is tested as well).
# 3. Fiber check at every residue base point over the roots of G (and a = oo if needed): all points of C over
#    the root (including b = oo), the residue shape f*, and the (c,w) analysis of engine.jl.
include("common.jl")

function swapQP(P::QP)
    QP([(j, i, n, d) for (i, j, n, d) in P.t])
end

# derivative of a QP in its first (k=1) or second (k=2) variable
function dQP(P::QP, k)
    QP([k == 1 ? (i - 1, j, n * i, d) : (i, j - 1, n * j, d) for (i, j, n, d) in P.t if (k == 1 ? i : j) > 0])
end
# chart polynomial: replace a by 1/r (ra) and/or b by 1/s (sb) with formal degrees Da, Db
chartQP(P::QP, ra, sb, Da, Db) = QP([(ra ? Da - i : i, sb ? Db - j : j, n, d) for (i, j, n, d) in P.t])

# Local analysis at a degenerate residue point of C (zero shape or rank loss), on the branch through it.
# Valid when the point is the reduction of a characteristic-zero point of the same degenerate kind (checked
# separately against the exact sets) and the first derivative along the branch is nonzero modulo p.
function local_check(C, fs, ma, nb, da, db, a0, a1, b0, b1, zeroshape::Bool)
    L = parent(a0)
    ra = iszero(a1); sb = iszero(b1)
    x0 = ra ? a1 * inv(a0) : a0 * inv(a1)
    y0 = sb ? b1 * inv(b0) : b0 * inv(b1)
    Cc = chartQP(C, ra, sb, ma, nb)
    fc = [chartQP(x, ra, sb, da, db) for x in fs]
    Cx = evalQP(dQP(Cc, 1), x0, y0); Cy = evalQP(dQP(Cc, 2), x0, y0)
    if iszero(Cx) && iszero(Cy)
        return (:degenerate, ["singular point of C"])
    end
    dx, dy = iszero(Cy) ? (zero(L), one(L)) : (one(L), -Cx * inv(Cy))
    f0 = [evalQP(x, x0, y0) for x in fc]
    f1 = [evalQP(dQP(x, 1), x0, y0) * dx + evalQP(dQP(x, 2), x0, y0) * dy for x in fc]
    if zeroshape
        @assert all(iszero, f0)
        all(iszero, f1) && return (:degenerate, ["zero shape of order >= 2"])
        return fiber_check(f1)
    end
    Q0 = Qmat(f0); Q1 = Qmat(f1)
    dM = elem_type(L)[]
    for j in 1:7
        A = delrow(Q0, j); B = delrow(Q1, j)
        s = zero(L)
        for r in 1:6, c in 1:6
            iszero(B[r, c]) && continue
            s += (-1)^(r + c) * det(delrowcol(A, r, c)) * B[r, c]
        end
        push!(dM, (-1)^(j - 1) * s)
    end
    all(iszero, dM) && return (:degenerate, ["rank loss of order >= 2"])
    return fiber_check(f0; Mgiven=dM)
end

function main()
    spec = JSON.parsefile(ARGS[1])
    p = parse(Int, ARGS[2])
    name = spec["name"]
    fs = [QP(x) for x in spec["fstar"]]
    C = QP(spec["curve"])
    if get(spec, "swap", false)
        fs = [swapQP(x) for x in fs]; C = swapQP(C)
    end
    da = maximum(degs(x)[1] for x in fs); db = maximum(degs(x)[2] for x in fs)
    ma, nb = degs(C)
    @assert nb >= 1 "fiber variable must occur in C"
    println("[$name] p=$p  shape degrees (a,b) = ($da,$db), curve degrees ($ma,$nb)"); flush(stdout)
    K = GF(p)
    Ka, a = polynomial_ring(K, "a")
    Kb, bb = polynomial_ring(K, "b")
    dks = [(7, 180), (7, 396), (1, 198), (1, 426)]   # (pivot row, degree in f*) for P1(7), P2(7), P1(1), P2(1)
    which = length(ARGS) >= 3 ? [parse(Int, x) for x in split(ARGS[3], ",")] : [1, 2, 3, 4]
    Ds = [dks[k][2] * (nb * da + db * ma) for k in 1:4]
    Dmax = maximum(Ds[which])
    println("[$name] degree bounds D = ", Ds[which]); flush(stdout)
    # coefficients of C as polynomials in b at a0
    function Cb(a0)
        cs = [zero(K) for _ in 0:nb]
        for (i, j, n, d) in C.t
            cs[j+1] += coefK(K, n, d) * a0^i
        end
        Kb(cs)
    end
    xs = elem_type(K)[]; ys = [elem_type(K)[] for _ in 1:4]
    a0i = 0
    t0 = time()
    while length(xs) < Dmax + 1
        a0 = K(a0i); a0i += 1
        Cp = Cb(a0)
        degree(Cp) < nb && continue
        vals = [one(K) for _ in 1:4]
        for (fac, e) in factor(Cp)
            if degree(fac) == 1
                L = K; beta = -coeff(fac, 0) * inv(coeff(fac, 1))
            else
                L, beta = finite_field(fac, "beta")
            end
            f = [evalQP(x, L(a0), beta) for x in fs]
            ev = Dict{Int,Any}()
            for k in which
                r = dks[k][1]
                haskey(ev, r) || (ev[r] = elim_values(f, r))
                v = (k == 1 || k == 3) ? ev[r][1] : ev[r][2]
                nv = L === K ? v : norm(v)
                vals[k] *= K(nv)^e
            end
        end
        push!(xs, a0)
        for k in which
            push!(ys[k], leading_coefficient(Cp)^(dks[k][2] * db) * vals[k])
        end
        if length(xs) % 20000 == 0
            println("  $(length(xs)) points, $(round(time() - t0; digits=1)) s"); flush(stdout)
        end
    end
    println("[$name] values computed: $(length(xs)) points in $(round(time() - t0; digits=1)) s"); flush(stdout)
    FP = Native.GF(p)
    Fa, _ = polynomial_ring(FP, "a")
    tofp(x) = FP(lift(ZZ, x))
    G = zero(Fa)
    fullany = false
    for k in which
        n = Ds[k] + 1
        P = interpolate(Fa, [tofp(x) for x in xs[1:n]], [tofp(y) for y in ys[k][1:n]])
        # check the remaining points
        extra = all(evaluate(P, tofp(xs[i])) == tofp(ys[k][i]) for i in n+1:length(xs))
        println("[$name] P$(k): degree $(degree(P)) (bound $(Ds[k])), consistent at $(length(xs) - n) extra points: $extra")
        @assert !iszero(P) "eliminant vanishes identically"
        fullany |= degree(P) == Ds[k]
        G = gcd(G, P)
    end
    println("[$name] gcd G of the eliminants: degree $(degree(G)); some eliminant of full formal degree: $fullany")
    open("runs/$(name)_p$(p).G", "w") do io
        println(io, join([string(lift(ZZ, coeff(G, i))) for i in 0:degree(G)], " "))
    end
    fl = factor(G)
    println("[$name] factors of G (degree^multiplicity): ", sort([(degree(f), e) for (f, e) in fl]))
    flush(stdout)
    # fiber checks
    nexcl = 0; bad = []
    function check_base(Lab, a0, a1, b0, b1, label)
        f = [evalQPh(x, a0, a1, b0, b1, da, db) for x in fs]
        res = fiber_check(f)
        println("   base $label: ", res[1], " ", res[2:end]); flush(stdout)
        if res[1] == :degenerate && (res[2] == ["zero shape"] || res[2] == ["rank below six"])
            loc = local_check(C, fs, ma, nb, da, db, a0, a1, b0, b1, res[2][1] == "zero shape")
            println("      local analysis: ", loc); flush(stdout)
            res = loc
        end
        res[1] == :excluded ? (nexcl += 1) : push!(bad, (label, res))
    end
    function fiber_over(La, a0, a1, label)
        # points of C over [a0:a1]: roots of C^h(a0,a1; b) in P^1
        Lb, b = polynomial_ring(La, "b")
        cs = [zero(La) for _ in 0:nb]
        for (i, j, n, d) in C.t
            cs[j+1] += coefK(La, n, d) * a0^i * a1^(ma - i)
        end
        Cp = Lb(cs)
        if iszero(Cp)
            push!(bad, (label, "C vanishes identically over this base value"))
            println("   $label: C vanishes identically"); return
        end
        for (fac, e) in factor(Cp)
            if degree(fac) == 1
                check_base(La, a0, a1, -coeff(fac, 0) * inv(coeff(fac, 1)), one(La), "$label, b rational")
            else
                Lbb, beta = finite_field(fac, "bb")
                check_base(Lbb, Lbb(a0), Lbb(a1), beta, one(Lbb), "$label, b of degree $(degree(fac))")
            end
        end
        if degree(Cp) < nb
            check_base(La, a0, a1, one(La), zero(La), "$label, b = oo")
        end
    end
    for (fac0, e) in fl
        fac = Ka([K(lift(ZZ, coeff(fac0, i))) for i in 0:degree(fac0)])
        if degree(fac) == 1
            a0 = -coeff(fac, 0) * inv(coeff(fac, 1))
            fiber_over(K, a0, one(K), "a = $a0")
        else
            KA, alpha = finite_field(fac, "alpha")
            fiber_over(KA, alpha, one(KA), "a root of degree-$(degree(fac)) factor")
        end
    end
    if !fullany
        fiber_over(K, one(K), zero(K), "a = oo")
    end
    println("[$name] RESULT: excluded base points $nexcl, unresolved $(length(bad))")
    for x in bad
        println("   unresolved: ", x)
    end
end

main()
