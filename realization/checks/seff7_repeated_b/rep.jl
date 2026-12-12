# Check B of seff7_repeated: prescribed repeated node c_pi = c_pj, imposed as an extra residual row
# w * (c_pi - c_pj) (not by substitution, as eo7r.jl does). Builds on effb.jl, copied unchanged from
# ../seff7_search_b/ (check B of seff7_search, its own code); nothing from ../../effective_order/ is used.
# Real unknowns only.
include(joinpath(@__DIR__, "effb.jl"))
using .EffB, LinearAlgebra, Printf, Random
import ForwardDiff

# position of a_{i,k} in the tableau part of the unknown vector (EffB ordering; c_2 free)
function apos(cfg::EffB.Cfg, i::Int, k::Int)
    pos = 1
    for ii in 2:cfg.s, kk in 1:ii-1
        (cfg.mode == :d1 && ii == cfg.s && kk == 1) && continue
        (ii == i && kk == k) && return pos
        pos += 1
    end
    error("no unknown a_$i$k")
end

# hinge rows: all pairs except (pi, pj); size rows as in EffB
function rep_rows(A::AbstractMatrix{T}, b, cfg::EffB.Cfg, pi, pj, w) where {T}
    s = cfg.s
    c = vec(sum(A, dims=2))
    rows = T[w * (c[pi] - c[pj])]
    if cfg.delta > 0
        for i in 1:s-1, j in i+1:s
            (i == pi && j == pj) && continue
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

# plain residual (for tests): [gamma E; rep rows]
function make_plain_rep(cfg::EffB.Cfg, tb, pi, pj; w=1.0)
    e = EffB.exact_char(tb, Float64)
    function f(x::AbstractVector{T}) where {T}
        Eg, A, b = EffB.residual_core(x, cfg, tb, e)
        return vcat(Eg, rep_rows(A, b, cfg, pi, pj, w))
    end
    return f
end

# fast residual and Jacobian: same chain rule as EffB.make_fast (real case), extra rows from rep_rows
function make_fast_rep(cfg::EffB.Cfg, tb, pi, pj; w=1.0)
    @assert !cfg.cplx
    @assert 1 <= pi < pj <= cfg.s
    @assert !(cfg.mode == :d1 && pj == cfg.s) "d1 with pj = s is singular in this parametrization"
    nth = EffB.ntheta(cfg)
    nb = length(tb.betaidx)
    n = nth + nb
    N = length(tb.names)
    e = EffB.exact_char(tb, Float64)
    function tabfun(th::AbstractVector{T}) where {T}
        zz = vcat(th, zeros(T, nb))
        A, b, _ = EffB.unpack(zz, cfg, tb)
        al = EffB.alpha_rk_bil(A, b, tb)
        return vcat(al, rep_rows(A, b, cfg, pi, pj, w))
    end
    jcfg = ForwardDiff.JacobianConfig(tabfun, zeros(nth), ForwardDiff.Chunk{min(nth, 12)}())
    bcols = tb.betaidx
    function fj(x::Vector{Float64}; wantJ=true)
        th = x[1:nth]
        bz = x[nth+1:n]
        tv = tabfun(th)
        al = tv[1:N]
        extra = tv[N+1:end]
        beta = zeros(N); beta[bcols] = bz
        E, DEa, DEb = EffB.E_and_derivs(al, beta, tb, e)
        r = vcat(E, extra)
        wantJ || return r, nothing
        Tt = ForwardDiff.jacobian(tabfun, th, jcfg)
        J = zeros(N + length(extra), n)
        J[1:N, 1:nth] = DEa * Tt[1:N, :]
        J[1:N, nth+1:n] = DEb[:, bcols]
        J[N+1:end, 1:nth] = Tt[N+1:end, :]
        return r, J
    end
    return fj, n
end

# start: EffB.make_start (unif nodes etc.), then a_{pj,1} reset so that c_pj = c_pi
function make_start_rep(rng, cfg::EffB.Cfg, tb, pi, pj; isc=0.5)
    x = EffB.make_start(rng, cfg, tb, :unif; isc=isc)
    ci = pi == 1 ? 0.0 : sum(x[apos(cfg, pi, k)] for k in 1:pi-1)
    x[apos(cfg, pj, 1)] = ci - sum((x[apos(cfg, pj, k)] for k in 2:pj-1); init=0.0)
    return x
end

# diagnostics in any precision: res (E rows only), |c_pi - c_pj|, closest other pair, max|A,b|,
# rd = max_k |a_pi,k - a_pj,k|, sd = max_{|u| <= p-1} |(A Phi(u))_pi - (A Phi(u))_pj|,
# D(1) defect max|b^T (A + C - I)|, classical order
function diag_rep(A::AbstractMatrix{T}, b::AbstractVector{T}, beta, tb, pi, pj) where {T}
    s = length(b)
    RT = real(T)
    e = EffB.exact_char(tb, RT)
    _, Phi = EffB.alpha_rk(A, b, tb)
    al = [sum(b .* Phi[k]) for k in eachindex(tb.names)]      # bilinear (no conjugation for complex)
    E = EffB.Eres(al, beta, tb, e) .* RT.(tb.gamI)
    res = maximum(abs, E)
    c = vec(sum(A, dims=2))
    con = abs(c[pi] - c[pj])
    gapo = RT(Inf); pr = (0, 0)
    for i in 1:s-1, j in i+1:s
        (i == pi && j == pj) && continue
        d = abs(c[i] - c[j])
        if d < gapo
            gapo = d; pr = (i, j)
        end
    end
    rd = maximum(abs(A[pi, k] - A[pj, k]) for k in 1:s)
    sd = zero(RT)
    for k in eachindex(tb.names)
        tb.ord[k] <= tb.p - 1 || continue
        v = A * Phi[k]
        sd = max(sd, abs(v[pi] - v[pj]))
    end
    d1 = maximum(abs, transpose(b) * (A + Diagonal(c) - I))
    clo = 0
    for q in 1:tb.p
        ok = all(abs(al[k] - e[k]) * tb.gam[k] < sqrt(eps(RT)) for k in eachindex(al) if tb.ord[k] == q)
        ok || break
        clo = q
    end
    mx = max(maximum(abs, A), maximum(abs, b))
    return (res=res, con=con, gapo=gapo, pr=pr, rd=rd, sd=sd, d1=d1, clo=clo, mx=mx, c=c)
end

# 256-bit refinement: unknowns z = (A strict lower, b, beta on orders 2..p-1), residual [gamma E; c_pi - c_pj],
# damped Gauss-Newton with mu = ||r||^2 (as EffB.refine), so c_pi = c_pj is solved for, not substituted.
# Stops at the first value below target and returns the best iterate (near a positive-dimensional solution set the
# step with mu = ||r||^2 can jump away again once ||r|| is tiny).
function refine_rep(z0::Vector{BigFloat}, s::Int, tb, pi, pj; iters=30, target=big"1e-62")
    cfg = EffB.Cfg(s, tb.p, :full, false, 0.0, 0.0, NaN)
    e = EffB.exact_char(tb, BigFloat)
    function f(x::AbstractVector{T}) where {T}
        Eg, A, _ = EffB.residual_core(x, cfg, tb, e)
        c = vec(sum(A, dims=2))
        return vcat(Eg, c[pi] - c[pj])
    end
    x = copy(z0)
    hist = BigFloat[]
    r = f(x)
    push!(hist, maximum(abs, r))
    xbest = copy(x)
    for it in 1:iters
        J = ForwardDiff.jacobian(f, x)
        nr2 = get(ENV, "REFMU", "r2") == "r1" ? sqrt(dot(r, r)) : dot(r, r)   # damping mu = ||r||^2 (default) or ||r||
        M = J' * J + nr2 * I
        h = try
            -(cholesky(Symmetric(M)) \ (J' * r))
        catch err
            err isa PosDefException || rethrow()
            -(qr(J, ColumnNorm()) \ r)
        end
        x = x + h
        r = f(x)
        push!(hist, maximum(abs, r))
        hist[end] == minimum(hist) && (xbest = copy(x))
        hist[end] < target && break
        (!isfinite(hist[end]) || (it >= 12 && hist[end] > big"1e-25")) && break
    end
    A, b, beta = EffB.unpack(xbest, cfg, tb)
    return xbest, A, b, beta, hist
end
