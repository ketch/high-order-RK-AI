# Julia port of quadstruct.make_fast for designs with rows = "pivot" and bfree = true
# (search/quadstruct.py). The design comes from data/design_<name>.json (export_design.py).
#   x(z): node c_i = fixed value or z[param] of its group; row i of A: entries at the free columns
#         are z[zoff+1 : zoff+nfree], entries at the pivot columns solve the stage-order conditions
#         sum_j a_ij c_j^(k-1) = c_i^k / k, k = 1..q_i; b_i = z[boff + ...] at the weighted stages.
#   residual: [order conditions gamma(t) b.Phi(t) - 1 of x(z); wD * D(1); bound terms if bound set].
#   Jacobian: order rows = J_x(x(z)) * dx/dz (triangular kernel, ForwardDiff for dx/dz); other rows by
#   ForwardDiff. Same as quadstruct.make_fast (JAX for dx/dz there).
using JSON, ForwardDiff, LinearAlgebra
include(joinpath(@__DIR__, "..", "reduced_ns", "trijac_kernel.jl"))   # resjac!

const QSDATA = joinpath(@__DIR__, "data")

struct QSDesign
    name::String; s::Int; p::Int; nparams::Int
    node_group::Vector{Int}                    # stage -> group (1-based)
    gval::Vector{Float64}; gparam::Vector{Int}  # group value (if fixed) or param index (1-based, 0 = fixed)
    rows::Vector{NamedTuple{(:i, :q, :piv, :free, :zoff), Tuple{Int, Int, Vector{Int}, Vector{Int}, Int}}}
    bstages::Vector{Int}; boff::Int
    wD::Float64; bound::Float64
end

function loaddesign(name)
    d = JSON.parsefile(joinpath(QSDATA, "design_$(name).json"))
    gval = [g["value"] === nothing ? NaN : Float64(g["value"]) for g in d["groups"]]
    gparam = [g["param"] === nothing ? 0 : g["param"] + 1 for g in d["groups"]]
    rows = [(i = r["i"], q = r["q"], piv = Vector{Int}(r["pivots"]), free = Vector{Int}(r["free"]),
             zoff = r["zoff"] === nothing ? -1 : r["zoff"]) for r in d["rows"]]
    QSDesign(d["name"], d["s"], d["p"], d["nparams"], Vector{Int}(d["node_group"]) .+ 1, gval, gparam,
             rows, Vector{Int}(d["bstages"]), d["boff"], Float64(d["wD"]),
             d["bound"] === nothing ? Inf : Float64(d["bound"]))
end

function nodes(D::QSDesign, z::AbstractVector{E}) where {E}
    gv = [D.gparam[k] == 0 ? E(D.gval[k]) : z[D.gparam[k]] for k in eachindex(D.gval)]
    [gv[D.node_group[i]] for i in 1:D.s]
end

function build(D::QSDesign, z::AbstractVector{E}) where {E}
    s = D.s; c = nodes(D, z); A = zeros(E, s, s)
    for r in D.rows
        i, q = r.i, r.q
        rhs = [c[i]^k / k for k in 1:q]
        for (m, j) in enumerate(r.free)
            a = z[r.zoff + m]; A[i, j] = a
            for k in 1:q; rhs[k] -= a * c[j]^(k - 1); end
        end
        V = [c[j]^(k - 1) for k in 1:q, j in r.piv]
        A[i, r.piv] = V \ rhs
    end
    b = zeros(E, s)
    for (m, i) in enumerate(D.bstages); b[i] = z[D.boff + m]; end
    A, b, c
end

function tox(D::QSDesign, z::AbstractVector{E}) where {E}
    A, b, _ = build(D, z); x = E[]
    for i in 1:D.s, j in 1:i-1; push!(x, A[i, j]); end
    vcat(x, b)
end

function extra(D::QSDesign, z::AbstractVector{E}) where {E}
    A, b, c = build(D, z); out = E[]
    D.wD != 0 && append!(out, D.wD .* (vec(b' * A) .- b .* (1 .- c)))
    isfinite(D.bound) && append!(out, max.(zero(E), abs.(tox(D, z)) .- D.bound))
    out
end

struct QSTab; n::Int; kind::Vector{Int}; out::Vector{Int}; lft::Vector{Int}; rgt::Vector{Int}; sel::Vector{Int}; w::Vector{Float64}; end
function loadtable(s, p)
    d = JSON.parsefile(joinpath(QSDATA, "table_s$(s)_p$(p).json"))
    kind = Int[]; out = Int[]; lft = Int[]; rgt = Int[]
    for L in d["levels"]
        eo, ei, so, sl, sr = (Vector{Int}(v) .+ 1 for v in L)
        append!(kind, zeros(Int, length(eo))); append!(out, eo); append!(lft, ei); append!(rgt, ones(Int, length(eo)))
        append!(kind, ones(Int, length(so))); append!(out, so); append!(lft, sl); append!(rgt, sr)
    end
    QSTab(d["n"], kind, out, lft, rgt, Vector{Int}(d["selected"]) .+ 1, Float64.(d["gamma"]))
end

# residual / Jacobian closures with their own buffers
function make_rj(D::QSDesign)
    T = loadtable(D.s, D.p); s = D.s; m = s * (s - 1) ÷ 2; nt = length(T.sel)
    P = zeros(s, T.n); dP = zeros(m, s, T.n); rbuf = zeros(nt); c0 = ones(nt); Jx = zeros(nt, m + s)
    nex = length(extra(D, zeros(D.nparams)))
    nres = nt + nex
    function f!(r, z, _ = nothing)
        x = tox(D, z)
        resjac!(rbuf, Jx, P, dP, x, s, T.kind, T.out, T.lft, T.rgt, T.sel, T.w, c0)
        r[1:nt] .= rbuf; r[nt+1:end] .= extra(D, z); r
    end
    function j!(J, z, _ = nothing)
        x = tox(D, z)
        resjac!(rbuf, Jx, P, dP, x, s, T.kind, T.out, T.lft, T.rgt, T.sel, T.w, c0)
        J[1:nt, :] .= Jx * ForwardDiff.jacobian(zz -> tox(D, zz), z)
        J[nt+1:end, :] .= ForwardDiff.jacobian(zz -> extra(D, zz), z); J
    end
    f!, j!, nres, nt
end
