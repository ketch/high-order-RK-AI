# Claim 3: the points of the multiplicity-one layer of H, checked in their residue fields.
# For each irreducible factor g of the layer (field K = F_p[k]/g, kappa = class of k):
#   C(kappa, x) has full degree 29; Dx = Dbin(kappa, x) (interpolated at x = 0..480); gcd(Cx, Dx) has degree 1,
#   root xi; Phi(c) at (kappa, xi): degree 6, a_0 != 0, gcd(Phi, Phi') of degree 1, root gamma != 0;
#   C = Phi = Phi_c = 0; Jacobian of (C, Phi, Phi_c) in (k, x, c), full 3x3 and (C_k Phi_x - C_x Phi_k) Phi_cc;
#   C_x != 0; chart guards, v_1, v_5, Hankel faces nonzero; opposite prefix P7, P12 of full degrees 7, 12, gcd 1.
# Usage: julia simple.jl chart.txt p factors.txt first last [mode]
include("common.jl")

"Evaluator for a QQ mpoly in 5 or 7 variables: list of (Int coefficient mod p, exponent vector)."
function mpoly_terms(P, p)
    out = Tuple{Int,Vector{Int}}[]
    for t in 1:length(P)
        c = coeff(P, t)
        num = numerator(c); den = denominator(c)
        @assert mod(den, p) != 0
        cm = mod(Int(mod(num, p)) * invmod(Int(mod(den, p)), p), p)
        push!(out, (cm, exponent_vector(P, t)))
    end
    return out
end

function eval_terms(terms, vals, K)
    s = zero(K)
    for (c, e) in terms
        t = K(c)
        for (j, ej) in enumerate(e)
            ej > 0 && (t *= vals[j]^ej)
        end
        s += t
    end
    return s
end

"Evaluate a dense Int (k,x) coefficient matrix at (kv, xv) in K."
function eval_dense(M, kv, xv, K)
    s = zero(K)
    for j in size(M, 2):-1:1
        acc = zero(K)
        for i in size(M, 1):-1:1
            acc = acc * kv + K(M[i, j])
        end
        s = s * xv + acc
    end
    return s
end
dk_dense(M, p) = size(M, 1) == 1 ? zeros(Int, 1, size(M, 2)) : [mod(i * M[i+1, j], p) for i in 1:size(M, 1)-1, j in 1:size(M, 2)]
dx_dense(M, p) = size(M, 2) == 1 ? zeros(Int, size(M, 1), 1) : [mod(j * M[i, j+1], p) for i in 1:size(M, 1), j in 1:size(M, 2)-1]

struct Setup
    p::Int
    Cm::Matrix{Int}; Ck::Matrix{Int}; Cx::Matrix{Int}
    Vm::Vector{Matrix{Int}}; Vk::Vector{Matrix{Int}}; Vx::Vector{Matrix{Int}}
    guards::Vector{Tuple{String,Matrix{Int}}}
    mT::Vector{Vector{Tuple{Int,Vector{Int}}}}            # m_i(v)
    dmT::Matrix{Vector{Tuple{Int,Vector{Int}}}}           # d m_i / d v_j
    dbT::Vector{Tuple{Int,Vector{Int}}}                   # Dbin(a)
    Kend::Vector{Int}
    momm::Matrix{Int}                                     # i! j!/(i+j+2)! mod p, i = 1..5, j = 1..7
end

function make_setup(chartfile, p)
    chart = read_chart(chartfile)
    Cm = dense_modp(chart["C"], p)
    Vm = [dense_modp(chart["v$l"], p) for l in 1:5]
    S, vs, Q, M = symbolic_minors()
    mT = [mpoly_terms(M[i], p) for i in 1:7]
    dmT = [mpoly_terms(derivative(M[i], vs[j]), p) for i in 1:7, j in 1:5]
    A, as, Db = symbolic_dbin()
    dbT = mpoly_terms(change_base_ring(QQ, Db), p)
    # Hankel faces of the stage-nine row (end_checks README), in (k, x)
    hf = [
        Dict((2, 0) => 6, (1, 0) => -15, (0, 0) => 10),
        Dict((2, 0) => 6, (1, 1) => -4, (1, 0) => -11, (0, 1) => 5, (0, 0) => 5),
        Dict((1, 2) => 6, (1, 1) => -15, (1, 0) => 10, (0, 3) => -4, (0, 2) => 9, (0, 1) => -5)]
    tomat(d) = begin
        mk = maximum(first.(collect(keys(d)))); mx = maximum(last.(collect(keys(d))))
        Mt = zeros(Int, mk + 1, mx + 1)
        for ((i, j), c) in d
            Mt[i+1, j+1] = mod(c, p)
        end
        Mt
    end
    guards = [("k", tomat(Dict((1, 0) => 1))), ("k-1", tomat(Dict((1, 0) => 1, (0, 0) => -1))),
              ("x", tomat(Dict((0, 1) => 1))),
              ("guard2 = k^7 x^2 (k-1)^3", dense_modp(chart["guard2"], p)),
              ("v1 (guard4)", dense_modp(chart["guard4"], p)), ("v5 (guard3 = guard5)", dense_modp(chart["guard3"], p)),
              ("Hankel 6k^2-15k+10", tomat(hf[1])), ("Hankel 6k^2-4kx-11k+5x+5", tomat(hf[2])),
              ("Hankel 6kx^2-15kx+10k-4x^3+9x^2-5x", tomat(hf[3]))]
    info = [("x-1", tomat(Dict((0, 1) => 1, (0, 0) => -1))), ("x-k", tomat(Dict((0, 1) => 1, (1, 0) => -1))),
            ("2k-1", tomat(Dict((1, 0) => 2, (0, 0) => -1))), ("2x-1", tomat(Dict((0, 1) => 2, (0, 0) => -1)))]
    momm = zeros(Int, 5, 7)
    for i in 1:5, j in 1:7
        r = mom(i, j)
        momm[i, j] = mod(Int(mod(numerator(r), p)) * invmod(Int(mod(denominator(r), p)), p), p)
    end
    st = Setup(p, Cm, dk_dense(Cm, p), dx_dense(Cm, p), Vm, [dk_dense(V, p) for V in Vm], [dx_dense(V, p) for V in Vm],
               vcat(guards, [("info " * n, m) for (n, m) in info]), mT, dmT, dbT, [mod(k, p) for k in KEND], momm)
    return st
end

det3(a, b, c, d, e, f, g, h, i) = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)

"Opposite-prefix polynomials P7 = DV - EU, P12 = P^h(D, E), P15 = P^h(U, V) in G, from moments S[1..7] in K."
function prefix_polys(S, K)
    RG, G = polynomial_ring(K, "G")
    H = [S[j+1] - G * S[j] for j in 1:6]
    Hk = [H[1+i+l] for i in 0:2, l in 0:3]          # 3 x 4
    pl = Vector{typeof(G)}(undef, 4)
    for l in 0:3
        cols = [c for c in 1:4 if c != l + 1]
        m3 = det3(Hk[1, cols[1]], Hk[1, cols[2]], Hk[1, cols[3]], Hk[2, cols[1]], Hk[2, cols[2]], Hk[2, cols[3]],
                  Hk[3, cols[1]], Hk[3, cols[2]], Hk[3, cols[3]])
        pl[l+1] = isodd(l) ? -m3 : m3
    end
    # kernel check: sum_l H_{1+i+l} p_l = 0
    for i in 0:2
        @assert iszero(sum(Hk[i+1, l+1] * pl[l+1] for l in 0:3))
    end
    D = 2 * sum(pl[l+1] * S[l+4] * K(invmod((l + 3) * (l + 4), Int(characteristic(K)))) for l in 0:3)
    E = sum(pl[l+1] * S[l+3] * K(invmod((l + 2) * (l + 3), Int(characteristic(K)))) for l in 0:3)
    U = 2 * sum(pl[l+1] * H[l+3] * K(invmod(l + 3, Int(characteristic(K)))) for l in 0:3)
    V = sum(pl[l+1] * H[l+2] * K(invmod(l + 2, Int(characteristic(K)))) for l in 0:3)
    P7 = D * V - E * U
    P12 = sum(pl[l+1] * D^l * E^(3 - l) for l in 0:3)
    P15 = sum(pl[l+1] * U^l * V^(3 - l) for l in 0:3)
    return P7, P12, P15, pl, G
end

"Signed minors, sextic coefficients and Dbin at a shape v (vector in K^5)."
function scale_data(st, v, K)
    m = [eval_terms(st.mT[i], v, K) for i in 1:7]
    a = [K(st.Kend[i]) * m[i] for i in 1:7]
    return m, a
end

"All checks at one residue point (kappa, xi, gamma) in K. Returns a Dict of results."
function point_checks(st, K, κ, ξ, γ)
    res = Dict{String,Any}()
    v = [eval_dense(st.Vm[l], κ, ξ, K) for l in 1:5]
    m, a = scale_data(st, v, K)
    Rc, c = polynomial_ring(K, "c")
    Φ = sum(a[i+1] * c^i for i in 0:6)
    res["C"] = iszero(eval_dense(st.Cm, κ, ξ, K))
    res["Phi"] = iszero(evaluate(Φ, γ))
    res["Phi_c"] = iszero(evaluate(derivative(Φ), γ))
    Φcc = evaluate(derivative(derivative(Φ)), γ)
    Ck = eval_dense(st.Ck, κ, ξ, K); Cx = eval_dense(st.Cx, κ, ξ, K)
    vk = [eval_dense(st.Vk[l], κ, ξ, K) for l in 1:5]; vx = [eval_dense(st.Vx[l], κ, ξ, K) for l in 1:5]
    dmk = [sum(eval_terms(st.dmT[i, j], v, K) * vk[j] for j in 1:5) for i in 1:7]
    dmx = [sum(eval_terms(st.dmT[i, j], v, K) * vx[j] for j in 1:5) for i in 1:7]
    Φk = sum(K(st.Kend[i+1]) * dmk[i+1] * γ^i for i in 0:6)
    Φx = sum(K(st.Kend[i+1]) * dmx[i+1] * γ^i for i in 0:6)
    Φck = sum(i * K(st.Kend[i+1]) * dmk[i+1] * γ^(i - 1) for i in 1:6)
    Φcx = sum(i * K(st.Kend[i+1]) * dmx[i+1] * γ^(i - 1) for i in 1:6)
    Φc = evaluate(derivative(Φ), γ)
    Jfull = det3(Ck, Cx, zero(K), Φk, Φx, Φc, Φck, Φcx, Φcc)
    Jform = (Ck * Φx - Cx * Φk) * Φcc
    res["Jacobian formula equals full det"] = (Jfull == Jform)
    res["Jacobian unit"] = !iszero(Jfull)
    res["Phi_cc unit"] = !iszero(Φcc)
    res["C_x unit"] = !iszero(Cx)
    res["a_0 unit"] = !iszero(a[1]); res["a_6 unit"] = !iszero(a[7])
    res["gamma unit"] = !iszero(γ)
    res["deg gcd(Phi,Phi')"] = degree(gcd(Φ, derivative(Φ)))
    for (nm, M) in st.guards
        res["unit " * nm] = !iszero(eval_dense(M, κ, ξ, K))
    end
    # opposite prefix: physical f_i = v_i gamma^(5-i); S'_j = sum_i f_i i! j!/(i+j+2)!
    f = [v[i] * γ^(5 - i) for i in 1:5]
    S = [sum(f[i] * K(st.momm[i, j]) for i in 1:5) for j in 1:7]
    P7, P12, P15, pl, G = prefix_polys(S, K)
    res["deg P7"] = degree(P7); res["deg P12"] = degree(P12); res["deg P15"] = degree(P15)
    res["deg gcd(P7,P12)"] = degree(gcd(P7, P12))
    return res, Φ
end

function main()
    chartfile, p = ARGS[1], parse(Int, ARGS[2]); facfile = ARGS[3]
    first_i, last_i = parse(Int, ARGS[4]), parse(Int, ARGS[5])
    st = make_setup(chartfile, p)
    Fp = Native.GF(p); Rk, kk = polynomial_ring(Fp, "k")
    facs = [Rk([Fp(parse(BigInt, s)) for s in split(l)]) for l in eachline(facfile)]
    sort!(facs, by=degree)
    println("factors (sorted by degree): ", [degree(f) for f in facs])
    invs = [invmod(i, p) for i in 1:480]
    allok = true
    npts = 0
    for fi in first_i:min(last_i, length(facs))
        g = facs[fi]
        t0 = time()
        d = degree(g)
        if d == 1
            K = Fp; κ = -coeff(g, 0) // coeff(g, 1)
        else
            K, κ = Native.finite_field(g, "κ")
        end
        Rx, X = polynomial_ring(K, "x")
        lc = sum(K(st.Cm[i, 30]) * κ^(i - 1) for i in 1:49)
        @assert !iszero(lc)
        Cxp = Rx([sum(K(st.Cm[i, j]) * κ^(i - 1) for i in 1:49) for j in 1:30])
        @assert degree(Cxp) == 29
        vxk = [[sum(K(st.Vm[l][i, j]) * κ^(i - 1) for i in 1:15) for j in 1:9] for l in 1:5]
        vals = Vector{typeof(κ)}(undef, 481)
        for x0 in 0:480
            v = [begin acc = zero(K); for j in 9:-1:1; acc = acc * x0 + vxk[l][j]; end; acc end for l in 1:5]
            m, a = scale_data(st, v, K)
            vals[x0+1] = eval_terms(st.dbT, a, K)
        end
        dd = copy(vals)
        for lev in 1:480, i in 481:-1:lev+1
            dd[i] = (dd[i] - dd[i-1]) * invs[lev]
        end
        cf = [zero(K) for _ in 1:481]
        cf[1] = dd[481]; dg = 0
        for i in 480:-1:1
            node = i - 1
            cf[dg+2] = cf[dg+1]
            for t in dg:-1:1
                cf[t+1] = cf[t] - node * cf[t+1]
            end
            cf[1] = -node * cf[1] + dd[i]
            dg += 1
        end
        Dx = Rx(cf)
        @assert evaluate(Dx, K(77)) == vals[78] && evaluate(Dx, K(480)) == vals[481]
        G1 = gcd(Cxp, Dx)
        okg = degree(G1) == 1
        ξ = okg ? -coeff(G1, 0) // coeff(G1, 1) : zero(K)
        # repeated scale
        v = [eval_dense(st.Vm[l], κ, ξ, K) for l in 1:5]
        m, a = scale_data(st, v, K)
        Rc, c = polynomial_ring(K, "c")
        Φ = sum(a[i+1] * c^i for i in 0:6)
        G2 = gcd(Φ, derivative(Φ))
        okc = degree(Φ) == 6 && degree(G2) == 1
        γ = okc ? -coeff(G2, 0) // coeff(G2, 1) : zero(K)
        res, _ = point_checks(st, K, κ, ξ, γ)
        ok = okg && okc && res["C"] && res["Phi"] && res["Phi_c"] && res["Jacobian formula equals full det"] &&
             res["Jacobian unit"] && res["C_x unit"] && res["a_0 unit"] && res["a_6 unit"] && res["gamma unit"] &&
             res["deg gcd(Phi,Phi')"] == 1 && res["deg P7"] == 7 && res["deg P12"] == 12 && res["deg gcd(P7,P12)"] == 0 &&
             all(res["unit "*nm] for (nm, _) in st.guards if !startswith(nm, "info"))
        allok &= ok
        npts += d
        println("factor $fi (degree $d): gcd(C,D) degree $(degree(G1)), deg Phi $(degree(Φ)), gcd(Phi,Phi') degree $(degree(G2)); ",
                "checks ", ok ? "PASS" : "FAIL", "; $(round(time() - t0, digits=1)) s")
        for key in sort(collect(keys(res)))
            println("    $key: $(res[key])")
        end
        flush(stdout)
    end
    println("SUMMARY factors $first_i..$last_i: $npts geometric points, all checks ", allok ? "passed" : "FAILED")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
