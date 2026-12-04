# Julia port of the structured2.py parametrization x(z) (Stepanov-type designs), for NonlinearSolve.
#
# The design JSON (export_design.py) fixes everything that structured2.System computes once: nodes,
# free nodes, imposed stage orders, the small trees, the pivot plan of every row, node groups and the
# parameter offsets. Given z, build() reproduces structured2.System._build exactly:
#   row i: the stage-order equations M_i a_i = r_i (trees |t| <= q_i) are solved for the pivot entries
#   given the free entries z; consistency residuals M_i a_i - r_i; b from the node-group splits.
# Residuals (same order as structured2.System.res): [weighted order conditions of x(z); consistency;
# D(1) = b A - b.(1 - c)]. Jacobian: order rows J_x(x(z)) * dx/dz with the triangular kernel
# (../reduced_ns/trijac_kernel.jl) and ForwardDiff for dx/dz; ForwardDiff for the other rows.
using JSON, LinearAlgebra, ForwardDiff
include(joinpath(@__DIR__, "..", "reduced_ns", "trijac_kernel.jl"))

struct Design
    name::String; s::Int; p::Int; nparams::Int
    cfix::Vector{Float64}; free_nodes::Vector{Int}; qord::Vector{Int}; D1::Bool
    children::Vector{Vector{Int}}; tord::Vector{Int}; tgam::Vector{Float64}
    sel::Vector{Vector{Int}}; piv::Vector{Vector{Int}}           # per stage i (1-based); empty for i = 1
    gstages::Vector{Vector{Int}}; gw::Vector{Float64}
    off::Dict{String,UnitRange{Int}}
    # precomputed (avoid per-call allocation and string lookups)
    ct::Vector{Vector{Int}}; free::Vector{Vector{Int}}; zoff::Vector{UnitRange{Int}}
    coff::Vector{Int}; boff::Vector{UnitRange{Int}}
end

function loaddesign(path)
    d = JSON.parsefile(path)
    s = d["s"]
    cfix = [v === nothing ? 0.0 : Float64(v) for v in d["node"]]
    small = d["small"]
    sel = [Int[] for _ in 1:s]; piv = [Int[] for _ in 1:s]
    for (k, v) in d["plan"]
        i = parse(Int, k) + 1
        sel[i] = Vector{Int}(v["sel"]) .+ 1; piv[i] = Vector{Int}(v["piv"]) .+ 1
    end
    off = Dict(k => (v[1]+1):v[2] for (k, v) in d["offsets"])
    qord = Vector{Int}(d["order"]); tord = [t["order"] for t in small]
    free_nodes = Vector{Int}(d["free_nodes"]) .+ 1
    ct = [Int[] for _ in 1:s]; free = [Int[] for _ in 1:s]; zoff = [1:0 for _ in 1:s]
    for i in 2:s
        ct[i] = [t for t in eachindex(tord) if tord[t] <= qord[i]]
        free[i] = [j for j in 1:i-1 if !(j in piv[i])]
        zoff[i] = off["z$(i-1)"]
        @assert length(zoff[i]) == length(free[i])
    end
    coff = zeros(Int, s)
    for i in free_nodes
        coff[i] = first(off["c$(i-1)"])
    end
    ng = length(d["groups"])
    boff = [off["b$(g-1)"] for g in 1:ng]
    Design(d["name"], s, d["p"], d["nparams"], cfix, free_nodes, qord, d["D1"],
           [Vector{Int}(t["children"]) .+ 1 for t in small], tord,
           [Float64(t["gamma"]) for t in small], sel, piv,
           [Vector{Int}(g["stages"]) .+ 1 for g in d["groups"]], [Float64(g["w"]) for g in d["groups"]], off,
           ct, free, zoff, coff, boff)
end

"""A, b, c, cons for parameters z (any element type, for ForwardDiff)."""
function build(D::Design, z::AbstractVector{E}) where {E}
    s = D.s; nsm = length(D.tord)
    c = E.(D.cfix)
    for i in D.free_nodes
        c[i] = z[D.coff[i]]
    end
    A = zeros(E, s, s); cons = E[]
    phi = zeros(E, nsm, s)
    for t in 1:nsm
        phi[t, 1] = isempty(D.children[t]) ? one(E) : zero(E)
    end
    for i in 2:s
        q = D.qord[i]
        ct = D.ct[i]
        M = E[phi[t, j] for t in ct, j in 1:i-1]
        r = E[c[i]^D.tord[t] / D.tgam[t] for t in ct]
        sel, piv = D.sel[i], D.piv[i]
        free = D.free[i]
        zf = view(z, D.zoff[i])
        row = zeros(E, i - 1)
        row[free] = zf
        if !isempty(sel)
            Ms = M[sel, :]
            rhs = r[sel] - (isempty(free) ? zeros(E, length(sel)) : Ms[:, free] * zf)
            row[piv] = Ms[:, piv] \ rhs
        end
        append!(cons, M * row - r)
        A[i, 1:i-1] = row
        for t in 1:nsm                      # small trees are ordered by size: children come first
            v = one(E)
            for u in D.children[t]
                acc = zero(E)
                @inbounds for j in 1:i-1
                    acc += row[j] * phi[u, j]
                end
                v *= acc
            end
            phi[t, i] = v
        end
    end
    b = zeros(E, s)
    for (g, st) in enumerate(D.gstages)
        sp = z[D.boff[g]]
        b[st] = vcat(sp, [D.gw[g] - sum(sp; init = zero(E))])
    end
    return A, b, c, cons
end

"""[x_full (strict lower A row by row, then b); consistency; D(1)]."""
function small_fn(D::Design, z::AbstractVector{E}) where {E}
    A, b, c, cons = build(D, z)
    x = E[A[i, j] for i in 1:D.s for j in 1:i-1]
    out = vcat(x, b, cons)
    D.D1 && (out = vcat(out, vec(b' * A) .- b .* (1 .- c)))
    return out
end

# ---------------------------------------------------------------- order-condition kernel setup
struct Kernel
    s::Int; nt::Int; m::Int
    kind::Vector{Int}; out::Vector{Int}; lft::Vector{Int}; rgt::Vector{Int}
    sel::Vector{Int}; w::Vector{Float64}; c0::Vector{Float64}
    P::Matrix{Float64}; dP::Array{Float64,3}; r::Vector{Float64}; J::Matrix{Float64}
end

function Kernel(tablepath::String, s::Int)
    d = JSON.parsefile(tablepath)
    @assert d["s"] == s
    kind = Int[]; out = Int[]; lft = Int[]; rgt = Int[]
    for L in d["levels"]
        eo, ei, so, sl, sr = (Vector{Int}(v) .+ 1 for v in L)
        append!(kind, zeros(Int, length(eo))); append!(out, eo); append!(lft, ei); append!(rgt, ones(Int, length(eo)))
        append!(kind, ones(Int, length(so))); append!(out, so); append!(lft, sl); append!(rgt, sr)
    end
    sel = Vector{Int}(d["selected"]) .+ 1; w = Float64.(d["gamma"]); nt = length(sel)
    m = s * (s - 1) ÷ 2; n = d["n"]
    Kernel(s, nt, m, kind, out, lft, rgt, sel, w, ones(nt), zeros(s, n), zeros(m, s, n), zeros(nt), zeros(nt, m + s))
end

"""Order-condition residuals only (no Jacobian), as rkjit.res_only."""
function resonly!(K::Kernel, x::AbstractVector{Float64})
    s = K.s; m = K.m; P = K.P
    A = zeros(s, s); q = 0
    @inbounds for i in 1:s, j in 1:i-1
        q += 1; A[i, j] = x[q]
    end
    @inbounds for i in 1:s
        P[i, 1] = 1.0
    end
    @inbounds for idx in eachindex(K.kind)
        k = K.out[idx]; p = K.lft[idx]
        if K.kind[idx] == 0
            for i in 1:s
                acc = 0.0
                for j in 1:i-1
                    acc += A[i, j] * P[j, p]
                end
                P[i, k] = acc
            end
        else
            rr = K.rgt[idx]
            for i in 1:s
                P[i, k] = P[i, p] * P[i, rr]
            end
        end
    end
    @inbounds for t in eachindex(K.sel)
        k = K.sel[t]; acc = 0.0
        for i in 1:s
            acc += x[m+i] * P[i, k]
        end
        K.r[t] = K.w[t] * acc - K.c0[t]
    end
    return K.r
end

kernel!(K::Kernel, x::Vector{Float64}) =
    resjac!(K.r, K.J, K.P, K.dP, x, K.s, K.kind, K.out, K.lft, K.rgt, K.sel, K.w, K.c0)

"""Residual and Jacobian closures for NonlinearSolve (in-place)."""
function make_fj(D::Design, K::Kernel; RK = nothing)
    # RK: optional RevKernel2(K) (preferred) or RevKernel(K) from analysis/eval_scaling/trijac_slots.jl
    # (per-tree reverse mode; same r and J as kernel!). Default: forward kernel!.
    nx = D.s * (D.s - 1) ÷ 2 + D.s
    sf = z -> small_fn(D, z)
    cfg = ForwardDiff.JacobianConfig(sf, zeros(D.nparams), ForwardDiff.Chunk{min(D.nparams, 64)}())
    Dzx = zeros(nx, D.nparams); Jo = zeros(K.nt, D.nparams)
    function f!(r, z, _ = nothing)
        v = small_fn(D, z)
        resonly!(K, view(v, 1:nx))
        r[1:K.nt] .= K.r; r[K.nt+1:end] .= v[nx+1:end]; r
    end
    function j!(J, z, _ = nothing)
        v = small_fn(D, z)
        Dz = ForwardDiff.jacobian(sf, z, cfg)
        copyto!(Dzx, view(Dz, 1:nx, :))            # contiguous, so mul! uses BLAS
        if RK === nothing
            kernel!(K, v[1:nx]); mul!(Jo, K.J, Dzx)
        elseif hasproperty(RK, :JT)                 # RevKernel2: fills K.r and JT = J'; use JT directly
            kernel_rev2!(RK, v[1:nx]); mul!(Jo, transpose(RK.JT), Dzx)
        else                                        # RevKernel (older): fills K.r and K.J
            kernel_rev!(RK, v[1:nx]); mul!(Jo, K.J, Dzx)
        end
        J[1:K.nt, :] .= Jo
        J[K.nt+1:end, :] .= view(Dz, nx+1:size(Dz, 1), :); J
    end
    ncons = sum(count(<=(D.qord[i]), D.tord) for i in 2:D.s)
    nres = K.nt + ncons + (D.D1 ? D.s : 0)
    return f!, j!, nres
end
