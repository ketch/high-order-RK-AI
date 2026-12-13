# Checker B, round 7, task 2: scale-zero boundary branches (own code).
# usage: julia t2_boundary.jl BOUNDARY.txt NPREC
# For each proposed residue group (base polynomial h in a parameter w and coordinates in F_p[w]/h) and for the
# two rational cubics (exact, over Q[k]/(cubic)):
#   1. the regular rows rho_j (own derivation, code/d2_derive.py: rho_j = m_j(E)/c^j) vanish at c = 0;
#   2. the 6x6 Jacobian of rho in (k, X, D, T, s, beta) at c = 0 has unit determinant (smooth branch, parameter c);
#   3. guards at c = 0;
#   4. the formal arc to precision NPREC by Newton iteration in c;
#   5. tau along the arc from the unscaled reflected-plane code (core.jl), as a Laurent series: valuation and
#      leading coefficient (unit on every factor or not);
#   6. the scaled computation (basis e_j = c^(-b_j) t^j) with unit pivots only: tau = c^2 tauhat, tauhat regular,
#      and the value of tauhat at c = 0.
include(joinpath(@__DIR__, "iib7.jl"))

const md = moment_data()

# regular rows via the recurrence (identical to m_j(E)/c^j, checked symbolically in d2_derive.py)
function rho_rows(k, X, Dv, Tv, s, be, c)
    R = parent(k)
    n, La, Lb = iib_moments(k, X)
    _, Mi, w0, wJ, wf1 = md
    th = zero(R); f1 = zero(R); Jf1 = zero(R)
    for j in 1:6
        cj = c^j * n[j]
        th += toR(R, w0[j]) * cj
        f1 += toR(R, wf1[j]) * cj
        Jf1 += toR(R, wJ[j]) * cj
    end
    nn = Dict{Int,typeof(k)}(0 => th)
    for j in 1:6
        nn[j] = n[j]
    end
    r = Dict{Int,typeof(k)}(0 => c * Tv * Jf1 + (s - 2) * th + (1 - c * Tv) * f1 * inv(R(56)))
    for j in 1:6
        r[j] = j * Tv * nn[j-1] + (s - 2 - j) * nn[j]
    end
    rho = [j * Dv * r[j-1] - (j + 1) * r[j] - be * nn[j] for j in 1:6]
    return rho, nn, r, La, Lb
end

function status(x)
    iszero(x) && return "zero"
    is_unit(x) && return "unit"
    return "MIXED"
end

# Gaussian elimination over PS with pivots of valuation 0 and unit leading coefficient only
function solve_regular(Ain::Matrix, Bin::Matrix)
    A = copy(Ain); B = copy(Bin)
    n = size(A, 1); r = size(B, 2)
    goodpiv(x) = !iszero(x) && x.v == 0 && is_unit(x.c[1])
    for kk in 1:n
        piv = findfirst(i -> goodpiv(A[i, kk]), kk:n)
        piv === nothing && error("no regular unit pivot in column $kk")
        piv += kk - 1
        if piv != kk
            A[kk, :], A[piv, :] = A[piv, :], A[kk, :]
            B[kk, :], B[piv, :] = B[piv, :], B[kk, :]
        end
        il = inv(A[kk, kk])
        for j in 1:n; A[kk, j] *= il; end
        for j in 1:r; B[kk, j] *= il; end
        for i in 1:n
            i == kk && continue
            fct = A[i, kk]
            iszero(fct) && continue
            for j in 1:n; A[i, j] -= fct * A[kk, j]; end
            for j in 1:r; B[i, j] -= fct * B[kk, j]; end
        end
    end
    B
end
c0coef(x::PS) = x.v > 0 ? zero(x.par.base) : (x.v == 0 ? x.c[1] : error("negative valuation"))

# the scaled computation; b = basis exponents (e_j = c^(-b_j) t^j); returns tauhat and diagnostics
function scaled_tau(f, u, nn, rr, cc, b)
    R = parent(cc)
    A = R.base
    Hf1 = sum(pJ(f)) - f[2] * inv(R(56))
    Hu1 = sum(pJ(u)) - u[2] * inv(R(56))
    minval = typemax(Int)
    function sh(x, j)
        y = shiftc(x, j - b[j])
        iszero(y) || (minval = min(minval, y.v))
        y
    end
    rows = Matrix{typeof(cc)}(undef, 4, 6)
    Hr = Matrix{typeof(cc)}(undef, 2, 6); Tr = similar(Hr)
    for (ai, v, H1) in ((1, nn, Hf1), (2, rr, Hu1))
        for j in 1:6
            rows[2ai-1, j] = sh(v[j], j)
            rows[2ai, j] = sh(j * v[j-1], j)
            Hr[ai, j] = j >= 2 ? sh(j * (j - 1) * v[j-2], j) : begin
                y = shiftc(H1, 2 - b[1]); iszero(y) || (minval = min(minval, y.v)); y
            end
            Tr[ai, j] = sh(j * j * v[j-1], j)
        end
    end
    minval < 0 && return (ok = false, note = "negative valuation $minval among scaled entries")
    # pivot columns with a unit 4x4 minor at c = 0
    P = nothing
    for cand in [[3, 4, 5, 6], [1, 2, 3, 4], [2, 3, 4, 5], [1, 3, 4, 5], [1, 2, 5, 6], [1, 3, 5, 6], [2, 4, 5, 6], [1, 4, 5, 6],
                 [2, 3, 5, 6], [1, 2, 4, 6], [1, 2, 3, 6], [1, 2, 4, 5], [1, 3, 4, 6], [2, 3, 4, 6], [1, 2, 3, 5]]
        M0 = [c0coef(rows[i, j]) for i in 1:4, j in cand]
        d = try det_unitpivots(M0) catch; nothing end
        if d !== nothing && is_unit(d)
            P = cand; break
        end
    end
    P === nothing && return (ok = false, note = "no unit 4x4 minor of the scaled rows at c = 0")
    Q = [j for j in 1:6 if !(j in P)]
    X = solve_regular(rows[:, P], -rows[:, Q])
    Z = Matrix{typeof(cc)}(undef, 2, 6)
    for l in 1:2, j in 1:6
        Z[l, j] = j in P ? X[findfirst(==(j), P), l] : (j == Q[l] ? one(R) : zero(R))
    end
    # kernel check
    kerok = all(iszero(sum(rows[i, j] * Z[l, j] for j in 1:6)) for i in 1:4, l in 1:2)
    Hh = [sum(Z[l, j] * Hr[a, j] for j in 1:6) for l in 1:2, a in 1:2]
    Th = [sum(Z[l, j] * Tr[a, j] for j in 1:6) for l in 1:2, a in 1:2]
    dH = Hh[1, 1] * Hh[2, 2] - Hh[1, 2] * Hh[2, 1]
    (iszero(dH) || dH.v != 0 || !is_unit(dH.c[1])) && return (ok = false, note = "det Hhat not a unit at c = 0 (val $(iszero(dH) ? "inf" : dH.v))")
    Lh = solve_regular(permutedims(Hh), permutedims(Th))      # Hh^T Lh^T = Th^T  =>  Lh = Th Hh^{-1}
    Lh = permutedims(Lh)
    V = [sum(Lh[l, m] * Z[m, j] for m in 1:2) for l in 1:2, j in 1:6]
    W = Matrix{typeof(cc)}(undef, 2, 6)
    for l in 1:2, i in 1:6
        w = (i + 1) * Z[l, i]
        if i < 6
            w -= (i + 1) * shiftc(V[l, i+1], 1 - b[i+1] + b[i])
        end
        w += KPC[i+1] * shiftc(V[l, 1], 1 - b[1] + b[i])
        W[l, i] = w
        iszero(w) || w.v >= 0 || return (ok = false, note = "S entry with negative valuation")
    end
    Sh = [W[l, Q[m]] for l in 1:2, m in 1:2]
    memb = all(iszero(W[l, j] - sum(Sh[l, m] * Z[m, j] for m in 1:2)) for l in 1:2, j in 1:6)
    LS = Lh * Sh
    bb = LS[1, 1] + LS[2, 2]; tt = Sh[1, 1] + Sh[2, 2]
    trL = Lh[1, 1] + Lh[2, 2]; detL = Lh[1, 1] * Lh[2, 2] - Lh[1, 2] * Lh[2, 1]
    tauh = bb^2 - bb * tt * trL + tt^2 * detL
    return (ok = true, P = P, kernel = kerok, membership = memb, tauh = tauh, dH = dH)
end

# one group: A = residue algebra (or number field), vals = (k, X, D, T, s, beta) in A at c = 0, b = basis exponents
function run_group(name, A, vals, nprec, b; nbranch = 0, scaled = true)
    t0 = time()
    println("=== ", name, ": ", nbranch, " branches")
    k, X, Dv, Tv, s, be = vals
    rho0, nn0, rr0, La, Lb = rho_rows(k, X, Dv, Tv, s, be, zero(A))
    println("  rho_1..rho_6 at c = 0: ", [status(x) for x in rho0])
    all(iszero, rho0) || (println("  FAIL: not a solution at c = 0"); return nothing)
    n = nn0
    delta = 6 * k * X^2 - 15 * k * X + 10 * k - 4 * X^3 + 9 * X^2 - 5 * X
    M3, _ = rows456(Dv, n)
    piv = detm3(M3)
    gl = [("k", k), ("k-1", k - 1), ("X", X), ("delta", delta), ("D", Dv), ("T", Tv), ("D-T", Dv - Tv), ("D-X", Dv - X),
          ("T-X", Tv - X), ("n_1", n[1]), ("n_2", n[2]), ("n_3", n[3]), ("n_6", n[6]), ("L a", La), ("L b", Lb),
          ("affine pivot rows 4-6", piv), ("s", s), ("beta+2s-6", be + 2s - 6), ("beta+3s-12", be + 3s - 12), ("beta+4s-20", be + 4s - 20)]
    println("  guards and case data at c = 0: ", join([nm * " " * status(g) for (nm, g) in gl], ", "))
    # Jacobian at c = 0 (dual numbers)
    DR = DualRing(A)
    J0 = Matrix{typeof(k)}(undef, 6, 6)
    for i in 1:6
        dv = [Dual(vals[m], m == i ? one(A) : zero(A), DR) for m in 1:6]
        rr, _ = rho_rows(dv..., zero(DR))
        for r in 1:6
            J0[r, i] = rr[r].b
        end
    end
    dJ = det_unitpivots(J0)
    println("  6x6 Jacobian of rho at c = 0 in (k, X, D, T, s, beta): ", status(dJ))
    # Newton arc
    R = PSRing(A, nprec)
    cc = psgen(R)
    J0inv = solve_lin(J0, Matrix{typeof(k)}([i == j ? one(A) : zero(A) for i in 1:6, j in 1:6]))
    V = [psconst(R, v) for v in vals]
    it = 0
    while true
        rr, _ = rho_rows(V..., cc)
        all(iszero, rr) && break
        it += 1
        it > nprec + 5 && error("Newton did not converge")
        corr = [sum(psconst(R, J0inv[i, j]) * rr[j] for j in 1:6) for i in 1:6]
        V = [V[i] - corr[i] for i in 1:6]
    end
    rr, nn, rv, _, _ = rho_rows(V..., cc)
    println("  arc: ", it, " Newton steps; rows vanish to absolute precision ", minimum(absprec.(rr)),
            "; first coefficients of (k, X, D, T, s, beta): ", [V[i].v >= EXACT ? "exact" : (iszero(V[i]) ? "0" : (V[i].v > 0 ? "0" : "c0")) for i in 1:6])
    # order of the first variation: smallest m >= 1 with a nonzero c^m coefficient among the six coordinates
    fv = minimum([let x = V[i] - psconst(R, vals[i]); iszero(x) ? absprec(x) : x.v end for i in 1:6])
    println("  coordinates first vary at order c^", fv)
    # unscaled tau
    nd = Dict(j => nn[j] for j in 1:6)
    f = f_from(cc, nd, md)
    u, E = local_identity_residual(f, V[5], V[6], 1 - cc * V[3], 1 - cc * V[4])
    println("  local identity residual zero to precision: ", all(iszero, E), " (min abs prec ", minimum(absprec.(E)), ")")
    tau = try
        opposite(f, u).tau
    catch err
        println("  unscaled tau failed: ", first(sprint(showerror, err), 120)); nothing
    end
    if tau !== nothing
        println("  [M] unscaled tau: valuation ", iszero(tau) ? ">= $(absprec(tau)) (zero to precision)" : tau.v,
                ", leading coefficient ", lead_status(tau), ", relative precision ", length(tau.c))
    end
    if scaled
        sc = scaled_tau(f, u, nn, rv, cc, b)
        if sc.ok
            th = sc.tauh
            println("  scaled (b = ", b, "): pivot columns ", sc.P, ", kernel ", sc.kernel, ", membership ", sc.membership,
                    ", det Hhat(0) unit; tauhat valuation ", iszero(th) ? ">= $(absprec(th))" : th.v, ", leading ", lead_status(th))
            if tau !== nothing && !iszero(th)
                d = tau - shiftc(th, 2)
                println("  consistency tau - c^2 tauhat zero to precision ", iszero(d), " (abs prec ", absprec(d), ")")
            end
        else
            println("  scaled computation (b = ", b, "): ", sc.note)
        end
    end
    println("  time ", round(time() - t0, digits = 1), " s")
    flush(stdout)
    return tau
end

# minimal polynomial over F_p of an element x of F_p[w]/h (h squarefree): squarefree part of its
# characteristic polynomial (multiplication matrix)
function minpoly_res(x, h)
    d = degree(h); F = base_ring(h); W = gen(parent(h))
    M = zero_matrix(F, d, d)
    xp = lift(x)
    col = mod(xp, h)
    for i in 1:d
        for j in 0:d-1
            M[j+1, i] = coeff(col, j)
        end
        col = mod(col * W, h)
    end
    cp = charpoly(polynomial_ring(F, "K")[1], M)
    divexact(cp, gcd(cp, derivative(cp)))
end

bl = readlines(ARGS[1])
nprec = parse(Int, ARGS[2])
which = length(ARGS) >= 3 ? ARGS[3] : "all"
p = 1000003
F = GF(p)
Rw, w = polynomial_ring(F, "w")
function group(name)
    i = findfirst(==("group " * name), bl)
    d = Dict{String,Vector{Int}}()
    j = i + 1
    while j <= length(bl) && !startswith(bl[j], "group")
        sp = split(bl[j]); d[sp[1]] = parse.(Int, sp[2:end]); j += 1
    end
    d
end
topoly(v) = isempty(v) ? zero(Rw) : Rw([F(x) for x in v])
supp = Dict{String,Any}()
for (gname, kind, nb, b) in (("zero0", :k, 110, [1, 2, 3, 4, 5, 6]), ("zero1", :k, 80, [3, 2, 3, 4, 5, 6]),
                             ("zero2", :kD, 12, [1, 2, 3, 4, 5, 6]), ("third", :given, 24, [4, 5, 3, 4, 5, 6]))
    (which == "all" || which == gname) || continue
    g = group(gname)
    h = topoly(g["h"])
    h = divexact(h, leading_coefficient(h))
    println("group ", gname, ": deg h = ", degree(h), ", squarefree ", degree(gcd(h, derivative(h))) == 0)
    A, pr = residue_ring(Rw, h)
    X = pr(topoly(g["x"])); Dv = pr(topoly(g["D"])); Tv = pr(topoly(g["T"])); s = pr(topoly(g["s"])); be = pr(topoly(g["beta"]))
    k = kind == :k ? pr(w) : (kind == :kD ? pr(w) - Dv : pr(topoly(g["k"])))
    # minimal polynomial of k over F_p on this algebra (the k-support of the group)
    mk = minpoly_res(k, h)
    supp[gname] = mk
    println("  k-support: degree ", degree(mk), "; the parameter separates the ", degree(h), " points (h squarefree)")
    run_group("group " * gname, A, (k, X, Dv, Tv, s, be), nprec, b; nbranch = degree(h))
end

# k-supports: pairwise coprime, and coprime to the rational boundary supports
if which == "all"
    Rk, kv = polynomial_ring(F, "K")
    rat = Dict("sextic" => [1, -6, -9, 66, 585, -918, 360], "cubic 10k^3-7k^2+7k-1" => [-1, 7, -7, 10],
               "cubic 6k^3-9k^2-3k+1" => [1, -3, -9, 6], "(2k-1)(3k^2-3k-1)" => [1, 1, -9, 6])
    allsupp = Dict{String,Any}(nm => Rk([F(x) for x in cs]) for (nm, cs) in rat)
    for (nm, m) in supp
        allsupp["group " * nm] = m
    end
    println("k-support of group zero2 equals the sextic: ", allsupp["group zero2"] == divexact(allsupp["sextic"], leading_coefficient(allsupp["sextic"])))
    println("k-support of group third equals (2k-1)(3k^2-3k-1): ", allsupp["group third"] == divexact(allsupp["(2k-1)(3k^2-3k-1)"], leading_coefficient(allsupp["(2k-1)(3k^2-3k-1)"])))
    names = sort(collect(keys(allsupp)))
    for i in eachindex(names), j in i+1:length(names)
        g = gcd(allsupp[names[i]], allsupp[names[j]])
        degree(g) > 0 && println("  common k-values: ", names[i], " / ", names[j], " degree ", degree(g))
    end
    println("pairwise gcds of k-supports checked (lines above list any common factor)")
end

# the two rational cubics, exact over Q[k]/(cubic)
if which in ("all", "cubics")
    Qx, xq = polynomial_ring(QQ, "x")
    nprec_c = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 12
    for (cub, s0) in (([-1, 7, -7, 10], 7), ([1, -3, -9, 6], 9))
        K, a = number_field(Qx(cub), "a")
        vals = (a, 1 - a, K(1 // 2), K(1 // 2), K(s0), K(6 - 2 * s0))
        run_group("rational cubic " * string(cub) * ", s = " * string(s0), K, vals, nprec_c, [1, 2, 3, 4, 5, 6]; nbranch = 3, scaled = true)
    end
end
