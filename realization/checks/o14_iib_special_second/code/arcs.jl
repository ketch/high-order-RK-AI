# Arcs of the IIbeta source curve at infinite scale (supports cn, ct; T = v^l a, v = 1/c) and at zero scale
# (s = 11), computed exactly over the number fields of their centres with our own equations (base.jl).
# For each arc: own scaled system G(v, z) = 0 (rows times the least power of v that makes them polynomial;
# for q = 5 the extra unknown eta with n6 = v eta), check G(0, z0) = 0 and an invertible Jacobian at v = 0
# (unique smooth germ with parameter v), solve for the power series exactly, then compute v(h) and v(tau) with
# own code (trace.jl) and the orders of X, E3, n6, D, u, T, c, Delta.
# Centres: the files cn.dat, ct.dat of round 10 (data only: base polynomial and k, X, D, s, beta in its quotient
# algebra) and, for s = 11, the centre stated in the README (6k^3-9k^2+k+1 = 0, X = 1-k, D = T = 1/2, beta = -24).
include("base.jl")
include("series.jl")
include("trace.jl")

function readdat(path)
    rows = Vector{Vector{QQFieldElem}}()
    for l in readlines(path)
        a = parse.(BigInt, split(l))
        n = a[1]
        push!(rows, [QQ(a[2+2i], a[3+2i]) for i in 0:n-1])
    end
    rows
end

# structured evaluation of the scaled rows at series z = (k, X, D, a or T, s, b, eta)
function Gser(Kf, z, l, q, arc0)
    kS, XS, DS, aS, sS, bS, eS = z
    vS = monoLS(Kf, 1)
    cS = arc0 ? vS : monoLS(Kf, -1)
    TS = arc0 ? aS : shiftLS(aS, l)
    nn = Vector{Any}(undef, 6)
    for j in 1:6
        nn[j] = evS(Kf, NUP[j], kS, XS)
    end
    extra = nothing
    if !arc0 && q == 5
        extra = nn[6] - vS * eS
        nn[6] = vS * eS
    end
    n0 = sum(Kf(theta[j]) * (cS^j * nn[j]) for j in 1:6)
    f1 = sum(Kf(w_f1[i]) * (cS^i * nn[i]) for i in 1:6)
    J1 = sum(Kf(w_J1[i]) * (cS^i * nn[i]) for i in 1:6)
    one_ = constLS(Kf, one(Kf))
    rows = Any[]
    push!(rows, DS * (cS * TS * J1 + (sS - Kf(2) * one_) * n0 + (one_ - cS * TS) * (Kf(QQ(1, 56)) * f1)) - Kf(2) * (TS * n0) -
                (Kf(2) * (sS - Kf(3) * one_) + bS) * nn[1])
    for j in 2:6
        nm2 = j == 2 ? n0 : nn[j-2]
        push!(rows, Kf(j * (j - 1)) * (DS * TS * nm2) + Kf(j) * ((DS * sS - Kf(j + 1) * (DS + TS)) * nn[j-1]) +
                    (Kf((j + 1) * (j + 2)) * one_ - Kf(j + 1) * sS - bS) * nn[j])
    end
    if !arc0
        rows[1] = shiftLS(rows[1], q)
        rows[2] = shiftLS(rows[2], q - l)
    end
    extra === nothing ? rows : vcat(rows, [extra])
end

# evaluate a polynomial in (k, X) (prepared) at series
struct PrepKX
    terms::Vector{Tuple{QQFieldElem,Int,Int}}
end
PrepKX(p) = PrepKX([(cf, ex[1], ex[2]) for (cf, ex) in zip(coefficients(p), exponent_vectors(p))])
const NUP = [PrepKX(NU[j]) for j in 1:6]
function evS(Kf, P::PrepKX, kS, XS)
    mk = maximum(t[2] for t in P.terms); mx = maximum(t[3] for t in P.terms)
    pk = [constLS(Kf, one(Kf))]; for e in 1:mk; push!(pk, pk[end] * kS); end
    px = [constLS(Kf, one(Kf))]; for e in 1:mx; push!(px, px[end] * XS); end
    acc = nothing
    for (cf, a, b2) in P.terms
        t = Kf(cf) * (pk[a+1] * px[b2+1])
        acc = acc === nothing ? t : acc + t
    end
    acc
end
evConst(Kf, p, vals) = begin   # p in QR, vals = 7 constants
    acc = zero(Kf)
    for (cf, ex) in zip(coefficients(p), exponent_vectors(p))
        t = Kf(cf)
        for i in 1:7
            ex[i] > 0 && (t *= vals[i]^ex[i])
        end
        acc += t
    end
    acc
end

# numerical-free exact Jacobian at v = 0: perturb one unknown by a formal epsilon, using series in epsilon:
# we use the fact that G is polynomial; J[i,j] = d G_i / d z_j at v = 0 computed by evaluating G at
# z0 + e_j * w where w is an independent series variable is not available, so we differentiate symbolically
# via the identity G(z0 + t e_j)|_{v=0} as a polynomial in t (degree <= 12): evaluate at several rational t and
# interpolate the linear coefficient.
function jac0(Kf, z0, l, q, arc0, nz)
    z0 = length(z0) < 7 ? vcat(z0, [zero(Kf) for _ in 1:7-length(z0)]) : z0
    G0 = [coefLS(g, 0) for g in Gser(Kf, [constLS(Kf, x) for x in z0], l, q, arc0)]
    neq = length(G0)
    J = zero_matrix(Kf, neq, nz)
    deg = 16
    for j in 1:nz
        pts = [Kf(i) for i in 1:deg+1]
        valsj = Vector{Vector{typeof(z0[1])}}()
        for t in pts
            zz = copy(z0); zz[j] = zz[j] + t
            push!(valsj, [coefLS(g, 0) for g in Gser(Kf, [constLS(Kf, x) for x in zz], l, q, arc0)])
        end
        for i in 1:neq
            # Lagrange: derivative at 0 of the interpolating polynomial through (0,G0) and (t, vals)
            xs = vcat([zero(Kf)], pts); ys = vcat([G0[i]], [vv[i] for vv in valsj])
            n = length(xs); d = zero(Kf)
            for a in 1:n
                # derivative at 0 of Lagrange basis l_a
                if a == 1
                    d += ys[a] * sum(inv(xs[1] - xs[m]) for m in 2:n)
                else
                    w = inv(xs[a]) * prod(m == a || m == 1 ? one(Kf) : (-xs[m]) * inv(xs[a] - xs[m]) for m in 1:n)
                    # l_a(x) = prod_{m != a} (x - xs[m])/(xs[a]-xs[m]); l_a'(0) = prod_{m != a, m != 1} (-xs[m])/(xs[a]-xs[m]) * 1/(xs[a]-xs[1])
                    d += ys[a] * w
                end
            end
            J[i, j] = d
        end
    end
    J, G0
end

function run_arc(name, Kf, z0, l, q, arc0; NP = 36)
    TRUNC[] = NP + 12
    nz = (!arc0 && q == 5) ? 7 : 6
    z0 = z0[1:nz]
    J, G0 = jac0(Kf, z0, l, q, arc0, nz)
    @assert all(iszero, G0) "$name: centre does not satisfy the scaled system: $(G0)"
    @assert !iszero(det(J)) "$name: singular Jacobian at v = 0"
    Jinv = inv(J)
    z = [constLS(Kf, x) for x in z0]
    while length(z) < 7
        push!(z, zeroLS(Kf))
    end
    for N in 1:NP
        G = Gser(Kf, z, l, q, arc0)
        for g in G
            for e in 0:N-1
                @assert iszero(coefLS(g, e)) "$name residual at order $e"
            end
        end
        r = [coefLS(g, N) for g in G]
        delta = -(Jinv * matrix(Kf, nz, 1, r))
        for i in 1:nz
            z[i] = z[i] + monoLS(Kf, N, delta[i, 1])
        end
    end
    G = Gser(Kf, z, l, q, arc0)
    for g in G, e in 0:NP
        @assert iszero(coefLS(g, e))
    end
    kS, XS, DS, aS, sS, bS = z[1:6]
    cS = arc0 ? monoLS(Kf, 1) : monoLS(Kf, -1)
    TS = arc0 ? aS : shiftLS(aS, l)
    nser = [evS(Kf, NUP[j], kS, XS) for j in 1:6]
    hv = hdet(Kf, nser, cS, TS)
    tr = tauLS(Kf, nser, cS, TS, sS)
    # consistency: S g lies in U~ (pairs to zero with f, phi, Jf, Jphi) to the precision available
    ordf(p) = valLS(evS(Kf, PrepKX(p), kS, XS))
    uS = begin
        acc = nothing
        for (cf, ex) in zip(coefficients(CC.u), exponent_vectors(CC.u))
            t = Kf(cf) * (kS^ex[1] * XS^ex[2] * DS^ex[3])
            acc = acc === nothing ? t : acc + t
        end
        acc
    end
    out = (name = name, places = degree(Kf), vh = valLS(hv), hprec = hv.prec, vtau = valLS(tr.tau), tauprec = tr.tau.prec,
           vdetH = valLS(tr.detH), X = valLS(XS), E3 = ordf(E3), n6 = valLS(nser[6]), D = valLS(DS), u = valLS(uS),
           T = valLS(TS), c = valLS(cS), Delta = ordf(Delta), k = valLS(kS), km1 = valLS(kS - constLS(Kf, one(Kf))),
           dk = coefLS(kS, 1))
    out
end

function main_zs()
    # the two exact cubic zero-scale groups of round 7: X = 1 - k, D = T = 1/2, s = 7 or 9, beta = 6 - 2s
    Qx, x = polynomial_ring(QQ, "x")
    for (cub, nm) in ((10x^3 - 7x^2 + 7x - 1, "cubic 10k^3-7k^2+7k-1"), (6x^3 - 9x^2 - 3x + 1, "cubic 6k^3-9k^2-3k+1"))
        Kf, a = number_field(cub, "a")
        done = false
        for sv in (7, 9)
            z0 = [a, 1 - a, Kf(QQ(1, 2)), Kf(QQ(1, 2)), Kf(sv), Kf(6 - 2sv), zero(Kf)]
            G0 = [coefLS(g, 0) for g in Gser(Kf, [constLS(Kf, x) for x in z0], 0, 0, true)]
            all(iszero, G0) || continue
            t0 = time()
            res = run_arc("zero-scale $nm, s = $sv", Kf, z0, 0, 0, true; NP = 30)
            println(res, "   time $(round(time()-t0, digits=1)) s"); flush(stdout)
            done = true
        end
        @assert done "$nm: no s in (7, 9) fits"
    end
end

function main()
    if length(ARGS) >= 1 && ARGS[1] == "zs"
        return main_zs()
    end
    base = joinpath(@__DIR__, "..", "data")
    results = []
    todo = (length(ARGS) >= 1 && ARGS[1] == "rest") ? (("ct.dat", 6, 6),) : (length(ARGS) >= 1 && ARGS[1] == "arc0") ? () :
           (("cn.dat", 1, 5), ("cn.dat", 5, 5), ("ct.dat", 6, 6))
    for (file, l, q) in todo
        rows = readdat(joinpath(base, file))
        Qx, x = polynomial_ring(QQ, "x")
        bp = Qx(rows[1])
        @assert is_irreducible(bp)
        Kf, a = number_field(bp, "a")
        el(r) = sum(r[i] * a^(i - 1) for i in 1:length(r))
        k0, X0, D0, s0, b0 = el(rows[2]), el(rows[3]), el(rows[4]), el(rows[5]), el(rows[6])
        # initial a (and eta): the v = 0 system is a polynomial in (a, eta) of degree <= 1 in each (checked);
        # solve it equation by equation (an equation linear in one remaining unknown)
        nz = q == 5 ? 7 : 6
        zb = [k0, X0, D0, zero(Kf), s0, b0, zero(Kf)][1:nz]
        Gat(av, ev) = begin
            zz = copy(zb); zz[4] = av; nz == 7 && (zz[7] = ev)
            length(zz) < 7 && (zz = vcat(zz, [zero(Kf)]))
            [coefLS(g, 0) for g in Gser(Kf, [constLS(Kf, x) for x in zz], l, q, false)]
        end
        g00 = Gat(Kf(0), Kf(0)); g10 = Gat(Kf(1), Kf(0)) .- g00; g01 = Gat(Kf(0), Kf(1)) .- g00
        g11 = Gat(Kf(1), Kf(1)) .- g00 .- g10 .- g01
        for (av, ev) in ((2, 0), (0, 3), (2, 3), (-1, 5), (7, -2))
            pred = g00 .+ Kf(av) .* g10 .+ Kf(ev) .* g01 .+ Kf(av * ev) .* g11
            @assert Gat(Kf(av), Kf(ev)) == pred "v = 0 system not bilinear in (a, eta)"
        end
        for i in eachindex(g00)
            println("   eq $i: g00 ", iszero(g00[i]) ? 0 : "*", " g10 ", iszero(g10[i]) ? 0 : "*", " g01 ", iszero(g01[i]) ? 0 : "*", " g11 ", iszero(g11[i]) ? 0 : "*")
        end
        known = Dict{Symbol,Any}()
        nz == 6 && (known[:e] = zero(Kf))
        for _ in 1:4
            for i in eachindex(g00)
                ea = haskey(known, :a); ee = haskey(known, :e)
                if !ea && ee     # linear in a
                    cfa = g10[i] + known[:e] * g11[i]; c0 = g00[i] + known[:e] * g01[i]
                    !iszero(cfa) && (known[:a] = -c0 // cfa)
                elseif ea && !ee
                    cfe = g01[i] + known[:a] * g11[i]; c0 = g00[i] + known[:a] * g10[i]
                    !iszero(cfe) && (known[:e] = -c0 // cfe)
                elseif !ea && !ee && iszero(g00[i]) && iszero(g01[i]) && !iszero(g11[i])
                    # a (g10 + g11 eta) = 0 with a != 0 (a is the leading coefficient of T = v^l a)
                    known[:e] = -g10[i] // g11[i]
                elseif !ea && !ee && iszero(g10[i]) && iszero(g11[i]) && !iszero(g01[i])
                    known[:e] = -g00[i] // g01[i]
                elseif !ea && !ee && iszero(g01[i]) && iszero(g11[i]) && !iszero(g10[i])
                    known[:a] = -g00[i] // g10[i]
                end
            end
        end
        @assert haskey(known, :a) && haskey(known, :e) "initial a, eta not determined"
        @assert !iszero(known[:a]) "a = 0"
        @assert all(iszero, Gat(known[:a], known[:e]))
        z0 = copy(zb); z0[4] = known[:a]; nz == 7 && (z0[7] = known[:e])
        println("   $file l=$l: initial a = ", known[:a], ", eta = ", known[:e])
        t0 = time()
        res = run_arc("arc l=$l ($file)", Kf, vcat(z0, fill(zero(Kf), 7 - nz)), l, q, false)
        println(res, "   time $(round(time()-t0, digits=1)) s"); flush(stdout)
        push!(results, res)
    end
    # s = 11 at zero scale: 6k^3 - 9k^2 + k + 1 = (2k - 1)(3k^2 - 3k - 1); one run per irreducible factor
    Qx, x = polynomial_ring(QQ, "x")
    for (fac, _) in factor(6x^3 - 9x^2 + x + 1)
        if degree(fac) == 1
            Kf, a = number_field(x^2 - 2, "a")      # any field containing Q; k is rational here
            kv = Kf(-coeff(fac, 0) // coeff(fac, 1))
            nm = "arc0 s=11, k = $(kv) (rational root; computed in Q(sqrt2), 1 place)"
        else
            Kf, a = number_field(fac, "a"); kv = a
            nm = "arc0 s=11, k root of $(fac)"
        end
        z0 = [kv, 1 - kv, Kf(QQ(1, 2)), Kf(QQ(1, 2)), Kf(11), Kf(-24)]
        t0 = time()
        res = run_arc(nm, Kf, vcat(z0, [zero(Kf)]), 0, 0, true)
        println(res, "   time $(round(time()-t0, digits=1)) s"); flush(stdout)
        push!(results, res)
    end
end
main()
