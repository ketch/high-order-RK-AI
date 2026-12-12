# Check B of seff7_search: own code for effective order p with s explicit stages.
# Written from scratch for this check (no code from ../../effective_order/ or ../seff7_b/).
#
# Characters on rooted trees, "a first, then b" composition:
#   (a.b)(t) = sum over root subtrees S of t (S empty allowed)  b(S) * prod_{u in forest t\S} a(u),
# with b(empty) = 1, a(empty forest) = 1. Checked in test_effb.jl against concatenated RK tableaux.
# Effective order p:  E(t) = (alpha.beta)(t) - (beta.e)(t) = 0 for |t| <= p,
#   alpha = elementary weights b^T Phi(t), e(t) = 1/gamma(t), beta(.) = 0.
# beta(t) cancels in E(t) at |t| = order of t, so beta is needed on trees of order 2..p-1 only.

module EffB
using LinearAlgebra, Random, Printf
import ForwardDiff

# ---------------- trees ----------------
# A tree is stored by a parent array (vertex 1 is the root, par[1] = 0).
function canon(par::Vector{Int}, v::Int, inS=nothing)
    ch = String[]
    for w in eachindex(par)
        if par[w] == v && (inS === nothing || inS[w])
            push!(ch, canon(par, w, inS))
        end
    end
    sort!(ch)
    return "(" * join(ch) * ")"
end

function gen_trees(pmax::Int)
    reps = [Int[0]]
    names = [canon([0], 1)]
    seen = Set(names)
    level = [[0]]
    for n in 2:pmax
        newlevel = Vector{Vector{Int}}()
        for par in level, v in eachindex(par)
            q = vcat(par, v)
            c = canon(q, 1)
            if !(c in seen)
                push!(seen, c); push!(names, c); push!(reps, q); push!(newlevel, q)
            end
        end
        level = newlevel
    end
    return names, reps
end

subsize(par, v) = 1 + sum((subsize(par, w) for w in eachindex(par) if par[w] == v); init=0)

struct Tables
    p::Int
    names::Vector{String}
    idx::Dict{String,Int}
    ord::Vector{Int}
    gam::Vector{Float64}
    gamI::Vector{BigInt}
    kids::Vector{Vector{Int}}           # tree indices of the root's children
    terms::Vector{Vector{Tuple{Int,Vector{Int}}}}   # (S index or 0 for empty, forest indices)
    betaidx::Vector{Int}                # trees carrying beta unknowns (orders 2..p-1)
end

function build_tables(p::Int)
    names, reps = gen_trees(p)
    idx = Dict(n => i for (i, n) in enumerate(names))
    N = length(names)
    ord = [length(r) for r in reps]
    gamI = [prod(BigInt(subsize(r, v)) for v in eachindex(r)) for r in reps]
    gam = Float64.(gamI)
    kids = [[idx[canon(r, w)] for w in eachindex(r) if r[w] == 1] for r in reps]
    terms = Vector{Vector{Tuple{Int,Vector{Int}}}}(undef, N)
    for (k, par) in enumerate(reps)
        n = length(par)
        T = Tuple{Int,Vector{Int}}[]
        # S empty: forest = {t}
        push!(T, (0, [k]))
        for mask in 0:(2^(n - 1) - 1)
            inS = falses(n); inS[1] = true
            for v in 2:n
                inS[v] = (mask >> (v - 2)) & 1 == 1
            end
            ok = all(v -> !inS[v] || inS[par[v]], 2:n)
            ok || continue
            s = idx[canon(par, 1, inS)]
            f = [idx[canon(par, w)] for w in 2:n if !inS[w] && inS[par[w]]]
            push!(T, (s, sort(f)))
        end
        terms[k] = T
    end
    betaidx = [k for k in 1:N if 2 <= ord[k] <= p - 1]
    return Tables(p, names, idx, ord, gam, gamI, kids, terms, betaidx)
end

# elementary weights alpha(t) = b^T Phi(t), trees in generation order (children precede parents)
function alpha_rk(A::AbstractMatrix{T}, b::AbstractVector{T}, tb::Tables) where {T}
    s = length(b)
    N = length(tb.names)
    Phi = Vector{Vector{T}}(undef, N)
    al = Vector{T}(undef, N)
    for k in 1:N
        v = ones(T, s)
        for c in tb.kids[k]
            v = v .* (A * Phi[c])
        end
        Phi[k] = v
        al[k] = dot(b, v)   # real or bilinear use below: dot conjugates, so avoid for complex
    end
    return al, Phi
end

function alpha_rk_bil(A::AbstractMatrix{T}, b::AbstractVector{T}, tb::Tables) where {T}
    s = length(b)
    N = length(tb.names)
    Phi = Vector{Vector{T}}(undef, N)
    al = Vector{T}(undef, N)
    for k in 1:N
        v = ones(T, s)
        for c in tb.kids[k]
            v = v .* (A * Phi[c])
        end
        Phi[k] = v
        al[k] = sum(b .* v)  # bilinear, no conjugation
    end
    return al
end

# composition (a then b)(t)
function compose(a::AbstractVector, b::AbstractVector, tb::Tables)
    T = promote_type(eltype(a), eltype(b))
    out = Vector{T}(undef, length(tb.names))
    for k in eachindex(out)
        acc = zero(T)
        for (s, f) in tb.terms[k]
            bs = s == 0 ? one(T) : b[s]
            pa = one(T)
            for u in f
                pa *= a[u]
            end
            acc += bs * pa
        end
        out[k] = acc
    end
    return out
end

exact_char(tb::Tables, ::Type{T}) where {T} = [one(T) / T(tb.gamI[k]) for k in eachindex(tb.names)]

# E(t) for all trees (beta given on all trees; values at order-p trees irrelevant)
function Eres(al::AbstractVector, beta::AbstractVector, tb::Tables, e::AbstractVector)
    return compose(al, beta, tb) .- compose(beta, e, tb)
end

# ---------------- parametrization ----------------
struct Cfg
    s::Int
    p::Int
    mode::Symbol     # :full or :d1
    cplx::Bool
    delta::Float64   # node-gap hinge (0 = off)
    R::Float64       # size hinge (0 = off)
    c2fix::Float64   # NaN = free
end

function nunk_real(cfg::Cfg, tb::Tables)
    s = cfg.s
    na = div(s * (s - 1), 2)
    na -= (cfg.mode == :d1 ? 1 : 0)
    na -= (isnan(cfg.c2fix) ? 0 : 1)
    nb = cfg.mode == :d1 ? 0 : s
    return na + nb + length(tb.betaidx)
end

# returns A, b, beta (beta on all trees) from unknown vector z (eltype T, possibly complex)
function unpack(z::AbstractVector{T}, cfg::Cfg, tb::Tables) where {T}
    s = cfg.s
    A = zeros(T, s, s)
    pos = 1
    for i in 2:s, j in 1:i-1
        if i == 2 && j == 1 && !isnan(cfg.c2fix)
            A[2, 1] = T(cfg.c2fix); continue
        end
        if cfg.mode == :d1 && i == s && j == 1
            continue
        end
        A[i, j] = z[pos]; pos += 1
    end
    if cfg.mode == :d1
        A[s, 1] = one(T) - sum(A[s, 2:s-1])
        c = vec(sum(A, dims=2))
        b = zeros(T, s)
        b[s] = one(T)
        for j in s-1:-1:1
            acc = zero(T)
            for i in j+1:s
                acc += b[i] * A[i, j]
            end
            b[j] = acc / (one(T) - c[j])
        end
        b = b ./ sum(b)
    else
        b = T[z[pos + k] for k in 0:s-1]; pos += s
    end
    beta = zeros(T, length(tb.names))
    for k in tb.betaidx
        beta[k] = z[pos]; pos += 1
    end
    @assert pos == length(z) + 1
    return A, b, beta
end

function residual_core(z::AbstractVector{T}, cfg::Cfg, tb::Tables, e) where {T}
    A, b, beta = unpack(z, cfg, tb)
    al = alpha_rk_bil(A, b, tb)
    E = Eres(al, beta, tb, e)
    return E .* tb.gam, A, b
end

# real residual vector for LM (complex: stacked real and imaginary parts)
function make_fun(cfg::Cfg, tb::Tables)
    n = nunk_real(cfg, tb)
    s = cfg.s
    e = exact_char(tb, Float64)
    function f(x::AbstractVector{T}) where {T}
        z = cfg.cplx ? [complex(x[k], x[n + k]) for k in 1:n] : x
        Eg, A, b = residual_core(z, cfg, tb, e)
        rows = T[]
        if cfg.cplx
            append!(rows, real.(Eg)); append!(rows, imag.(Eg))
        else
            append!(rows, Eg)
        end
        if cfg.delta > 0
            c = vec(sum(A, dims=2))
            for i in 1:s-1, j in i+1:s
                d = abs(c[i] - c[j])
                d = max(d, 1e-300)
                push!(rows, max(zero(T), cfg.delta / d - 1))
            end
        end
        if cfg.R > 0
            for i in 2:s, j in 1:i-1
                push!(rows, max(zero(T), abs(A[i, j]) / cfg.R - 1))
            end
            for i in 1:s
                push!(rows, max(zero(T), abs(b[i]) / cfg.R - 1))
            end
        end
        return rows
    end
    return f, (cfg.cplx ? 2n : n)
end

# diagnostics at a point: res (max gamma|E| without hinge rows), gap, closest pair, max|A,b|
function diagnose(x::AbstractVector{Float64}, cfg::Cfg, tb::Tables)
    n = nunk_real(cfg, tb)
    z = cfg.cplx ? [complex(x[k], x[n + k]) for k in 1:n] : x
    Eg, A, b = residual_core(z, cfg, tb, exact_char(tb, Float64))
    res = maximum(abs, Eg)
    c = vec(sum(A, dims=2))
    gap = Inf; pr = (0, 0)
    for i in 1:cfg.s-1, j in i+1:cfg.s
        d = abs(c[i] - c[j])
        if d < gap
            gap = d; pr = (i, j)
        end
    end
    mx = max(maximum(abs, A), maximum(abs, b))
    return res, gap, pr, mx, A, b
end

# ---------------- fast residual + Jacobian (chain rule through alpha) ----------------
# The tableau part theta -> (alpha, hinge rows) is differentiated by ForwardDiff (cheap); the E part is
# differentiated by hand: E(t) = sum_terms [beta(S) prod alpha(F) - e(S) prod beta(F)].
function ntheta(cfg::Cfg)
    s = cfg.s
    na = div(s * (s - 1), 2) - (cfg.mode == :d1 ? 1 : 0) - (isnan(cfg.c2fix) ? 0 : 1)
    return na + (cfg.mode == :d1 ? 0 : s)
end

function E_and_derivs(al::AbstractVector{T}, beta::AbstractVector{T}, tb::Tables, e) where {T}
    N = length(tb.names)
    E = zeros(T, N)
    DEa = zeros(T, N, N)
    DEb = zeros(T, N, N)
    for k in 1:N
        g = tb.gam[k]
        acc = zero(T)
        for (s, f) in tb.terms[k]
            bs = s == 0 ? one(T) : beta[s]
            es = s == 0 ? one(T) : T(e[s])
            P = one(T); Q = one(T)
            for u in f
                P *= al[u]; Q *= beta[u]
            end
            acc += bs * P - es * Q
            if s != 0
                DEb[k, s] += g * P
            end
            for q in eachindex(f)
                pa = one(T); pb = one(T)
                for q2 in eachindex(f)
                    q2 == q && continue
                    pa *= al[f[q2]]; pb *= beta[f[q2]]
                end
                DEa[k, f[q]] += g * bs * pa
                DEb[k, f[q]] -= g * es * pb
            end
        end
        E[k] = g * acc
    end
    return E, DEa, DEb
end

function make_fast(cfg::Cfg, tb::Tables)
    s = cfg.s
    nth = ntheta(cfg)
    nb = length(tb.betaidx)
    n = nth + nb
    N = length(tb.names)
    e = exact_char(tb, Float64)
    # tableau part: real input [theta] or [Re theta; Im theta]
    function tabfun(th::AbstractVector{T}) where {T}
        zt = cfg.cplx ? [complex(th[k], th[nth + k]) for k in 1:nth] : th
        zz = vcat(zt, zeros(eltype(zt), nb))
        A, b, _ = unpack(zz, cfg, tb)
        al = alpha_rk_bil(A, b, tb)
        rows = cfg.cplx ? vcat(real.(al), imag.(al)) : copy(al)
        if cfg.delta > 0
            c = vec(sum(A, dims=2))
            for i in 1:s-1, j in i+1:s
                d = max(abs(c[i] - c[j]), 1e-300)
                push!(rows, max(zero(T), cfg.delta / d - 1))
            end
        end
        if cfg.R > 0
            for i in 2:s, j in 1:i-1
                push!(rows, max(zero(T), abs(A[i, j]) / cfg.R - 1))
            end
            for i in 1:s
                push!(rows, max(zero(T), abs(b[i]) / cfg.R - 1))
            end
        end
        return rows
    end
    nin = cfg.cplx ? 2nth : nth
    jcfg = ForwardDiff.JacobianConfig(tabfun, zeros(nin), ForwardDiff.Chunk{min(nin, 12)}())
    bcols = tb.betaidx
    function fj(x::Vector{Float64}; wantJ=true)
        if cfg.cplx
            th = vcat(x[1:nth], x[n+1:n+nth])
            bz = [complex(x[nth + k], x[n + nth + k]) for k in 1:nb]
        else
            th = x[1:nth]
            bz = x[nth+1:n]
        end
        if wantJ
            Tt = ForwardDiff.jacobian(tabfun, th, jcfg)
            tv = tabfun(th)
        else
            tv = tabfun(th)
        end
        al = cfg.cplx ? complex.(tv[1:N], tv[N+1:2N]) : tv[1:N]
        nal = cfg.cplx ? 2N : N
        hinge = tv[nal+1:end]
        beta = zeros(eltype(al), N); beta[bcols] = bz
        E, DEa, DEb = E_and_derivs(al, beta, tb, e)
        r = cfg.cplx ? vcat(real.(E), imag.(E), hinge) : vcat(E, hinge)
        wantJ || return r, nothing
        nh = length(hinge)
        if cfg.cplx
            Ea = [real.(DEa) -imag.(DEa); imag.(DEa) real.(DEa)]          # d[ReE;ImE]/d[Re al;Im al]
            Db = DEb[:, bcols]
            Eb = [real.(Db) -imag.(Db); imag.(Db) real.(Db)]              # d[ReE;ImE]/d[Re b;Im b]
            Jth = Ea * Tt[1:2N, :]                                          # wrt [Re th; Im th]
            J = zeros(2N + nh, 2n)
            # columns: x = [Re th (nth); Re beta (nb); Im th (nth); Im beta (nb)]
            J[1:2N, 1:nth] = Jth[:, 1:nth]
            J[1:2N, n+1:n+nth] = Jth[:, nth+1:2nth]
            J[1:2N, nth+1:n] = Eb[:, 1:nb]
            J[1:2N, n+nth+1:2n] = Eb[:, nb+1:2nb]
            J[2N+1:end, 1:nth] = Tt[2N+1:end, 1:nth]
            J[2N+1:end, n+1:n+nth] = Tt[2N+1:end, nth+1:2nth]
        else
            J = zeros(N + nh, n)
            J[1:N, 1:nth] = DEa * Tt[1:N, :]
            J[1:N, nth+1:n] = DEb[:, bcols]
            J[N+1:end, 1:nth] = Tt[N+1:end, :]
        end
        return r, J
    end
    return fj, (cfg.cplx ? 2n : n)
end

# ---------------- Levenberg-Marquardt (own implementation) ----------------
# Marquardt scaling (MINPACK-style D = running max of diag(J'J)), Nielsen damping update.
function lm(fj, x0::Vector{Float64}; maxit=2000, ftol=1e-28, stagn=300, scaling=:marquardt)
    x = copy(x0)
    r, J = fj(x)
    n = length(x)
    F = 0.5 * dot(r, r)
    JTJ = J' * J; g = J' * r
    D = scaling == :marquardt ? max.(diag(JTJ), 1e-12) : ones(n)
    mu = 1e-3 * (scaling == :marquardt ? maximum(D) : maximum(diag(JTJ)))
    nu = 2.0
    it = 0
    Fhist = Float64[F]
    while it < maxit
        it += 1
        M = JTJ + mu * Diagonal(D)
        h = try
            -(cholesky(Symmetric(M)) \ g)
        catch
            mu *= nu; nu *= 2; continue
        end
        xn = x + h
        rn, _ = fj(xn; wantJ=false)
        Fn = 0.5 * dot(rn, rn)
        pred = 0.5 * dot(h, mu * (D .* h) - g)
        rho = (isfinite(Fn) && pred > 0) ? (F - Fn) / pred : -1.0
        if rho > 0
            x = xn
            r, J = fj(x)
            F = 0.5 * dot(r, r)
            JTJ = J' * J; g = J' * r
            scaling == :marquardt && (D = max.(D, diag(JTJ)))
            mu *= max(1 / 3, 1 - (2rho - 1)^3); nu = 2.0
            push!(Fhist, F)
            if F < ftol
                break
            end
            # stagnation: less than 10% decrease of F over the last `stagn` accepted steps
            if length(Fhist) > stagn && F > 0.9 * Fhist[end - stagn] && F > 1e-22
                break
            end
        else
            mu *= nu; nu *= 2
            if nu > 1e30 || !isfinite(mu)
                break
            end
        end
        if norm(h) < 1e-16 * (norm(x) + 1e-16)
            break
        end
    end
    return x, F, it
end

# wrapper: (r, J) from a plain residual function by ForwardDiff (used in tests)
function fj_from_f(f, n)
    cfgJ = ForwardDiff.JacobianConfig(f, zeros(n), ForwardDiff.Chunk{min(n, 12)}())
    return (x; wantJ=true) -> (f(x), wantJ ? ForwardDiff.jacobian(f, x, cfgJ) : nothing)
end

# ---------------- starts ----------------
# kind :normal: all a_ij, b_i ~ N(0, isc^2); :unif: nodes c_i ~ U[-0.25, 1.25] (c_s = 1 in d1),
# a_ij (j >= 2) ~ N(0, isc^2), a_i1 from the row sum. beta ~ N(0, bsc^2). Complex: imaginary parts ~ N(0, isci^2).
function make_start(rng, cfg::Cfg, tb::Tables, kind::Symbol; isc=0.5, isci=0.3, bsc=0.05)
    s = cfg.s
    n = nunk_real(cfg, tb)
    x = Float64[]
    for i in 2:s, j in 1:i-1
        (i == 2 && j == 1 && !isnan(cfg.c2fix)) && continue
        (cfg.mode == :d1 && i == s && j == 1) && continue
        push!(x, isc * randn(rng))
    end
    if kind == :unif
        # rewrite a_i1 so that row sums are uniform nodes
        pos = 1
        Arow = Dict{Tuple{Int,Int},Int}()
        for i in 2:s, j in 1:i-1
            (i == 2 && j == 1 && !isnan(cfg.c2fix)) && continue
            (cfg.mode == :d1 && i == s && j == 1) && continue
            Arow[(i, j)] = pos; pos += 1
        end
        for i in 2:s
            haskey(Arow, (i, 1)) || continue
            ci = -0.25 + 1.5 * rand(rng)
            x[Arow[(i, 1)]] = ci - sum((x[Arow[(i, j)]] for j in 2:i-1); init=0.0)
        end
    end
    if cfg.mode != :d1
        bstart = get(ENV, "EFFB_BSTART", "normal")
        append!(x, bstart == "unit" ? (1 / s) .+ 0.3 * randn(rng, s) : isc * randn(rng, s))
    end
    append!(x, bsc * randn(rng, length(tb.betaidx)))
    @assert length(x) == n
    if cfg.cplx
        xi = isci * randn(rng, n)
        x = vcat(x, xi)
    end
    return x
end

# ---------------- high-precision refinement (full system, c_2 free) ----------------
# unknowns: A strict lower, b, beta (orders 2..p-1); damped Gauss-Newton with mu = ||r||^2.
function full_from(A, b, beta, tb)
    s = length(b)
    z = eltype(b)[]
    for i in 2:s, j in 1:i-1
        push!(z, A[i, j])
    end
    append!(z, b)
    append!(z, beta[tb.betaidx])
    return z
end

function refine(z0::Vector{Complex{BigFloat}}, s::Int, tb::Tables; iters=30, target=big"1e-70", cplx=true)
    cfg = Cfg(s, tb.p, :full, cplx, 0.0, 0.0, NaN)
    n = length(z0)
    e = exact_char(tb, BigFloat)
    function f(x::AbstractVector{T}) where {T}
        z = cplx ? [complex(x[k], x[n + k]) for k in 1:n] : x
        Eg, _, _ = residual_core(z, cfg, tb, e)
        return cplx ? vcat(real.(Eg), imag.(Eg)) : Eg
    end
    x = cplx ? vcat(real.(z0), imag.(z0)) : real.(z0)
    hist = BigFloat[]
    r = f(x)
    push!(hist, maximum(abs, r))
    for it in 1:iters
        J = ForwardDiff.jacobian(f, x)
        nr2 = dot(r, r)
        M = J' * J + nr2 * I
        h = try
            -(cholesky(Symmetric(M)) \ (J' * r))
        catch err
            err isa PosDefException || rethrow()
            -(qr(J, ColumnNorm()) \ r)      # fallback: pivoted QR least-squares step
        end
        x = x + h
        r = f(x)
        push!(hist, maximum(abs, r))
        if hist[end] < target
            break
        end
        if !isfinite(hist[end]) || (it >= 12 && hist[end] > big"1e-25")
            break       # not converging fast: stop (classified slow or spurious)
        end
    end
    z = cplx ? [complex(x[k], x[n + k]) for k in 1:n] : complex.(x)
    return z, hist
end

end # module
