# eo7r.jl: eo7.jl of seff7_search (2026-12-11) with a prescribed repeated node c_ri = c_rj (seff7_repeated, 2026-12-12).
#   rep=i,j    : (1 <= i < j <= s) c_j = c_i imposed by substitution (not a penalty):
#                mode full, or mode d1 with j < s: a_j1 = c_i - sum_{k>=2} a_jk (c_1 = 0);
#                mode d1 with j = s (so c_i = c_s = 1, 2 <= i <= s-2): a_i1 = 1 - sum_{k>=2} a_ik; D(1) column i then
#                reads sum_{k>i} w_k a_ki = 0 (b = w / sum w, w_s = 1), solved for a_si; w_i is a free unknown
#                (the last A/b unknown). The gap barrier skips the pair (i, j); gap in the log excludes it.
#                Log fields rd = max_k |a_ik - a_jk| (row difference) and sd = max_{|u| <= p-1} |(A Phi)_i(u) - (A Phi)_j(u)|
#                (stage B-series difference; sd = 0 means stages i, j can be merged: an (s-1)-stage method with the
#                same alpha through order p).
# Original header of eo7.jl:
# Residual and tables as in checks/seff7_b/eobj.jl (joint unknowns A, b, beta on trees of order 2..p-1; one row
# gamma(t) * ((alpha*beta)(t) - (beta*e)(t)) per tree with |t| <= p; bilinear b^T Phi, no conjugation), plus:
#   mode=d1    : D(1) reduction: c_s = 1 (a_s1 = 1 - sum_{j>=2} a_sj), b from b^T (A + C - I) = 0, sum b = 1
#   delta=g    : hinge rows wpen * max(0, g/|c_i - c_j| - 1) for all pairs i < j (c_1 = 0 included); zero when all
#                node gaps are >= g, so exact zeros of the augmented system are exact zeros of the original one
#   R=r        : hinge rows wpen * max(0, |x|/r - 1) for all a_ij and b_i (zero when max|A, b| <= r)
#   c2=v       : a_21 fixed (or "free")
#   start=random | file:path  (path: lines "A strict lower row by row, b" for s stages; cycled; noise added)
#   cplx=1     : complex unknowns (LM on real and imaginary parts; imaginary start scale isci); gap = complex modulus
#   hom=K      : homotopy on the rows of non-caterpillar trees, weight 0, 1e-3 .. 1 in K steps (each hmaxit
#                iterations), then the full system
# Usage: julia eo7.jl tabs=... out=... n=... seed=... [mode= c2= delta= R= wpen= isc= maxit= start= noise= hom=
#        hmaxit= tmax= nodes=]
using JSON, LinearAlgebra, ForwardDiff, NonlinearSolve, Random, Printf

struct Tab
    s::Int; p::Int; nt::Int
    children::Vector{Vector{Int}}
    einv::Vector{Float64}
    gam::Vector{Int}
    btrees::Vector{Int}
    rg::Vector{Float64}
    tm::Vector{Vector{Tuple{Float64, Vector{Int}, Int}}}
    cat::Vector{Bool}
end

function load(fn)
    D = JSON.parsefile(fn)
    ch = [Vector{Int}(c) for c in D["children"]]
    einv = [1.0 / g for g in D["gam"]]
    rows = D["rows"]
    tm = [[(Float64(t[1]), Vector{Int}(t[2]), Int(t[3])) for t in r["terms"]] for r in rows]
    Tab(D["s"], D["p"], D["nt"], ch, einv, Vector{Int}(D["gam"]), Vector{Int}(D["btrees"]), [Float64(r["gam"]) for r in rows], tm,
        [Bool(get(r, "cat", false)) for r in rows])
end

Base.@kwdef mutable struct Cfg
    mode::Symbol = :full
    fixc2::Union{Nothing, Float64} = nothing
    delta::Float64 = 0.0
    R::Float64 = 0.0
    wpen::Float64 = 1.0
    lam::Float64 = 1.0          # weight of non-caterpillar rows (homotopy)
    ri::Int = 0                 # repeated node c_ri = c_rj (0 = none)
    rj::Int = 0
end

# entries of A that are not unknowns (computed from the others)
function iselim(i, j, s, cfg)
    (cfg.mode == :d1 && i == s && j == 1) && return true
    cfg.ri == 0 && return false
    if cfg.mode == :d1 && cfg.rj == s
        return (i == cfg.ri && j == 1) || (i == s && j == cfg.ri)
    end
    return i == cfg.rj && j == 1
end
d1special(s, cfg) = cfg.ri > 0 && cfg.mode == :d1 && cfg.rj == s

nAbpar(s, cfg) = (cfg.mode == :full ? s * (s - 1) ÷ 2 + s : s * (s - 1) ÷ 2 - 1) - (cfg.fixc2 === nothing ? 0 : 1) -
                 (cfg.ri == 0 ? 0 : (d1special(s, cfg) ? 1 : 1))   # d1special: -a_i1 -a_si +w_i

function tableau(z::AbstractVector{T}, s, cfg) where {T}
    A = zeros(T, s, s); k = 0
    for i in 2:s, j in 1:i-1
        if i == 2 && j == 1 && cfg.fixc2 !== nothing
            A[i, j] = cfg.fixc2
        elseif iselim(i, j, s, cfg)
            continue
        else
            k += 1; A[i, j] = z[k]
        end
    end
    if cfg.ri > 0 && !d1special(s, cfg)
        ci = cfg.ri == 1 ? zero(T) : sum(A[cfg.ri, m] for m in 1:cfg.ri-1)
        A[cfg.rj, 1] = ci - sum(A[cfg.rj, m] for m in 2:cfg.rj-1; init = zero(T))
    end
    if cfg.mode == :full
        b = z[k+1:k+s]; k += s
    elseif d1special(s, cfg)
        ri = cfg.ri
        A[ri, 1] = one(T) - sum(A[ri, m] for m in 2:ri-1; init = zero(T))
        c = vec(sum(A, dims = 2))            # rows < s are complete
        w = zeros(T, s); w[s] = one(T)
        for j in s-1:-1:ri+1
            w[j] = sum(w[i] * A[i, j] for i in j+1:s) / (one(T) - c[j])
        end
        A[s, ri] = -sum(w[m] * A[m, ri] for m in ri+1:s-1; init = zero(T))
        A[s, 1] = one(T) - sum(A[s, j] for j in 2:s-1)
        c = vec(sum(A, dims = 2))
        w[ri] = z[k+1]; k += 1
        for j in ri-1:-1:1
            w[j] = sum(w[i] * A[i, j] for i in j+1:s) / (one(T) - c[j])
        end
        b = w ./ sum(w)
    else
        A[s, 1] = one(T) - sum(A[s, j] for j in 2:s-1)
        c = vec(sum(A, dims = 2))
        w = zeros(T, s); w[s] = one(T)
        for j in s-1:-1:1
            w[j] = sum(w[i] * A[i, j] for i in j+1:s) / (one(T) - c[j])
        end
        b = w ./ sum(w)
    end
    A, b, k
end

# inverse of tableau (for structured starts): z (A, b part) from a tableau
function zfromtab(A, b, s, cfg)
    z = promote_type(eltype(A), eltype(b))[]
    for i in 2:s, j in 1:i-1
        (i == 2 && j == 1 && cfg.fixc2 !== nothing) && continue
        iselim(i, j, s, cfg) && continue
        push!(z, A[i, j])
    end
    cfg.mode == :full && append!(z, b)
    d1special(s, cfg) && push!(z, b[cfg.ri] / b[s])
    z
end

npen(s, cfg) = (cfg.delta > 0 ? s * (s - 1) ÷ 2 : 0) + (cfg.R > 0 ? s * (s - 1) ÷ 2 + s : 0)

basefloat(::Type{T}) where {T <: ForwardDiff.Dual} = basefloat(ForwardDiff.valtype(T))
basefloat(::Type{Complex{T}}) where {T} = basefloat(T)
basefloat(::Type{T}) where {T} = T

function resid!(r, z::AbstractVector{T}, Tb, cfg) where {T}
    s = Tb.s; nt = Tb.nt
    A, b, nAb = tableau(z, s, cfg)
    Phi = ones(T, s, nt); APhi = zeros(T, s, nt); al = zeros(T, nt)
    for t in 1:nt
        for c in Tb.children[t]
            @views Phi[:, t] .*= APhi[:, c]
        end
        @views APhi[:, t] .= A * Phi[:, t]
        al[t] = sum(b[i] * Phi[i, t] for i in 1:s)
    end
    be = zeros(T, nt)
    for (k, t) in enumerate(Tb.btrees)
        be[t] = z[nAb+k]
    end
    big = basefloat(T) === BigFloat      # exact 1/gamma in BigFloat (refinement)
    for (ri, terms) in enumerate(Tb.tm)
        acc = zero(T)
        for (m, F, tr) in terms
            pa = one(T); pb = one(T)
            for u in F
                pa *= al[u]; pb *= be[u]
            end
            acc += tr == 0 ? m * (pa - pb) : m * (pa * be[tr] - (big ? pb / Tb.gam[tr] : pb * Tb.einv[tr]))
        end
        r[ri] = (Tb.cat[ri] ? 1.0 : cfg.lam) * Tb.rg[ri] * acc
    end
    q = length(Tb.tm)
    if cfg.delta > 0
        c = vec(sum(A, dims = 2))
        for i in 1:s, j in i+1:s
            q += 1
            if i == cfg.ri && j == cfg.rj
                r[q] = zero(T); continue
            end
            g = abs(c[i] - c[j])
            r[q] = g >= cfg.delta ? zero(T) : cfg.wpen * (cfg.delta / max(g, 1e-300) - 1)
        end
    end
    if cfg.R > 0
        for i in 2:s, j in 1:i-1
            q += 1; x = abs(A[i, j]); r[q] = x <= cfg.R ? zero(T) : cfg.wpen * (x / cfg.R - 1)
        end
        for i in 1:s
            q += 1; x = abs(b[i]); r[q] = x <= cfg.R ? zero(T) : cfg.wpen * (x / cfg.R - 1)
        end
    end
    r
end

# diagnostics at a repeated node: row difference, stage B-series difference (trees of order <= p-1), |c_i - c_j|
function treeorders(Tb)
    o = zeros(Int, Tb.nt)
    for t in 1:Tb.nt
        o[t] = 1 + sum((o[c] for c in Tb.children[t]); init = 0)
    end
    o
end
function repdiag(A, Tb, ri, rj)
    s = Tb.s; nt = Tb.nt; T = eltype(A)
    Phi = ones(T, s, nt); APhi = zeros(T, s, nt)
    for t in 1:nt
        for c in Tb.children[t]
            @views Phi[:, t] .*= APhi[:, c]
        end
        @views APhi[:, t] .= A * Phi[:, t]
    end
    o = treeorders(Tb)
    rd = maximum(abs(A[ri, k] - A[rj, k]) for k in 1:s)
    sd = maximum(abs(APhi[ri, t] - APhi[rj, t]) for t in 1:nt if o[t] <= Tb.p - 1)
    c = vec(sum(A, dims = 2))
    Float64(rd), Float64(sd), Float64(abs(c[ri] - c[rj]))
end

function parseargs(args)
    d = Dict{String, String}()
    for a in args
        k, v = split(a, "=", limit = 2); d[k] = v
    end
    d
end

function readstarts(fn)
    out = Vector{Vector{Float64}}()
    for l in eachline(fn)
        (startswith(l, "#") || isempty(strip(l))) && continue
        push!(out, [parse(Float64, w) for w in split(l)])
    end
    out
end

function main()
    o = parseargs(ARGS)
    Tb = load(o["tabs"]); s = Tb.s
    cfg = Cfg(mode = Symbol(get(o, "mode", "full")),
              fixc2 = get(o, "c2", "free") == "free" ? nothing : parse(Float64, o["c2"]),
              delta = parse(Float64, get(o, "delta", "0")), R = parse(Float64, get(o, "R", "0")),
              wpen = parse(Float64, get(o, "wpen", "1")))
    if haskey(o, "rep")
        ri, rj = parse.(Int, split(o["rep"], ","))
        (1 <= ri < rj <= s) || error("rep: need 1 <= i < j <= s")
        cfg.fixc2 === nothing || error("rep with c2 fixed not supported")
        (ri, rj) == (1, 2) && error("rep=1,2 means a_21 = 0")
        if cfg.mode == :d1 && rj == s
            (2 <= ri <= s - 2) || error("d1 with rep=i,s needs 2 <= i <= s-2 (c_s = 1; i = s-1 forces a_s,s-1 = 0)")
        end
        cfg.ri = ri; cfg.rj = rj
    end
    nstarts = parse(Int, o["n"]); seed = parse(Int, o["seed"]); pre = o["out"]
    isc = parse(Float64, get(o, "isc", "1")); maxit = parse(Int, get(o, "maxit", "2000"))
    tmax = parse(Float64, get(o, "tmax", "1e9"))
    hom = parse(Int, get(o, "hom", "0")); hmaxit = parse(Int, get(o, "hmaxit", "300"))
    noise = parse(Float64, get(o, "noise", "0.1"))
    startspec = get(o, "start", "random")
    nodes = get(o, "nodes", "normal")       # normal: a_ij ~ isc N(0,1); unif: c_i ~ U(-0.25, 1.25), rows random
    starts = startswith(startspec, "file:") ? readstarts(startspec[6:end]) : nothing
    nAb = nAbpar(s, cfg); nz = nAb + length(Tb.btrees); nE = length(Tb.tm); nr = nE + npen(s, cfg)
    cplx = get(o, "cplx", "0") == "1"; isci = parse(Float64, get(o, "isci", "0.3"))
    nx = cplx ? 2nz : nz; nrr = cplx ? 2nr : nr
    zc(x) = cplx ? complex.(x[1:nz], x[nz+1:end]) : x
    function g!(r, x)
        if cplx
            z = zc(x); rc = zeros(eltype(z), nr); resid!(rc, z, Tb, cfg)
            r[1:nr] .= real.(rc); r[nr+1:end] .= imag.(rc)
        else
            resid!(r, x, Tb, cfg)
        end
        r
    end
    rr = zeros(nrr)
    cfgJ = ForwardDiff.JacobianConfig(g!, rr, zeros(nx))
    f!(r, z, _) = g!(r, z)
    j!(Jm, z, _) = ForwardDiff.jacobian!(Jm, g!, rr, z, cfgJ)
    log = open(pre * ".log", "a"); solf = open(pre * ".sol", "a")
    println(log, "# eo7 s=$s p=$(Tb.p) ", join(["$k=$v" for (k, v) in sort(collect(o))], " "),
            " nz=$nz nE=$nE npen=$(nr - nE)")
    flush(log)
    rng = MersenneTwister(seed)
    bestres = Inf; T0 = time()
    for k in 1:nstarts
        time() - T0 > tmax && break
        z0 = zeros(nx)
        if starts === nothing
            if nodes == "unif"
                A = zeros(s, s); b = isc .* randn(rng, s)
                for i in 2:s
                    for j in 2:i-1
                        A[i, j] = isc * randn(rng)
                    end
                    A[i, 1] = (-0.25 + 1.5 * rand(rng)) - sum(A[i, 2:i-1])
                end
                cfg.fixc2 !== nothing && (A[2, 1] = cfg.fixc2)
                cfg.mode == :d1 && (A[s, 1] = 1 - sum(A[s, 2:s-1]))
                z0[1:nAb] .= zfromtab(A, b ./ sum(b), s, cfg)
            else
                z0[1:nAb] .= isc .* randn(rng, nAb)
            end
        else
            v = starts[(k-1) % length(starts) + 1]
            nA = s * (s - 1) ÷ 2
            A = zeros(s, s); kk = 0
            for i in 2:s, j in 1:i-1
                kk += 1; A[i, j] = v[kk]
            end
            b = v[nA+1:nA+s]
            zz = zfromtab(A, b, s, cfg)
            z0[1:nAb] .= zz .+ noise .* (abs.(zz) .+ 0.1) .* randn(rng, nAb)
        end
        cplx && (z0[nz+1:nz+nAb] .= isci .* randn(rng, nAb))
        t0 = time()
        z = z0; nst = 0; rc = "none"
        lams = hom > 0 ? vcat(0.0, exp10.(range(-3, 0, length = hom))) : [1.0]
        failed = false
        for (li, lam) in enumerate(lams)
            cfg.lam = lam
            mi = li == length(lams) ? maxit : hmaxit
            prob = NonlinearLeastSquaresProblem(NonlinearFunction(f!; jac = j!, resid_prototype = zeros(nrr)), z)
            sol = try
                solve(prob, LevenbergMarquardt(); maxiters = mi, abstol = 1e-15, reltol = 1e-15)
            catch err
                println(log, "start $k error $(typeof(err))"); flush(log); failed = true; break
            end
            z = sol.u; nst += sol.stats.nsteps; rc = string(sol.retcode)
        end
        cfg.lam = 1.0
        failed && continue
        okf = all(isfinite, z)
        x = z; z = zc(x)
        r = zeros(eltype(z), nr)
        okf && resid!(r, z, Tb, cfg)
        mx = okf && all(isfinite, r[1:nE]) ? maximum(abs, r[1:nE]) : Inf
        pmx = okf && nr > nE ? maximum(abs, r[nE+1:end]) : 0.0
        A, b, _ = tableau(z, s, cfg)
        imAb = max(maximum(abs ∘ imag, A), maximum(abs ∘ imag, b))
        c = vec(sum(A, dims = 2))
        gap, gi, gj = minimum((abs(c[i] - c[j]), j, i) for i in 2:s for j in 1:i-1 if !(j == cfg.ri && i == cfg.rj))
        rd, sd, rgap = cfg.ri > 0 ? repdiag(A, Tb, cfg.ri, cfg.rj) : (0.0, 0.0, 0.0)
        mAb = max(maximum(abs, A), maximum(abs, b))
        mbe = isempty(Tb.btrees) ? 0.0 : maximum(abs, z[nAb+1:end])
        @printf(log, "start %d ok %d res %.3e pen %.2e c2 %.4e imAb %.2e maxAb %.3e maxbeta %.3e gap %.2e pair %d%d rgap %.1e rd %.3e sd %.3e steps %d time %.2f %s\n",
                k, mx < 1e-10, mx, pmx, real(c[2]), imAb, mAb, mbe, gap, gi, gj, rgap, rd, sd, nst, time() - t0, rc)
        flush(log)
        zl = vcat([A[i, j] for i in 2:s for j in 1:i-1], b, z[nAb+1:end])
        line = join([repr(v) for v in (cplx ? vcat(real.(zl), imag.(zl)) : zl)], " ")
        if mx < 1e-10
            println(solf, "# start $k res $mx gap $gap maxAb $mAb (A strict lower row by row, b, beta on btrees)")
            println(solf, line); flush(solf)
        end
        if mx < bestres
            bestres = mx
            open(pre * ".best", "w") do io
                println(io, "# start $k res $mx gap $gap maxAb $mAb (A strict lower row by row, b, beta on btrees)")
                println(io, line)
            end
        end
    end
    close(log); close(solf)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
