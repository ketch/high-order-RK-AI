# Quick float64 test whether a float64 near-solution of psearch.jl is near a regular point of the solution set:
# Gauss-Newton on the free (masked) unknowns with the minimum-norm step from a truncated SVD (singular values below
# RTOL * largest dropped), step halving. Prints max |residual|, step norm and numerical rank per iteration.
# Quadratic decrease down to about 1e-14 indicates a nearby solution with a Jacobian of locally constant rank; a slow
# (linear) decrease with growing coefficients indicates a border point (no solution nearby).
# Usage: julia --project=ENV newton64.jl p widths solfile [ITERS] [RTOL]   (env TABSUFFIX=_lin for caterpillar trees)
using LinearAlgebra, JSON, Printf
include(get(ENV, "TRIJAC", joinpath(@__DIR__, "trijac_kernel.jl")))
const TABDIR = get(ENV, "TABDIR", joinpath(@__DIR__, "tables")); const TABSUFFIX = get(ENV, "TABSUFFIX", "")
p = parse(Int, ARGS[1]); widths = parse.(Int, split(ARGS[2], ",")); solfile = ARGS[3]
iters = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 30; rtol = length(ARGS) >= 5 ? parse(Float64, ARGS[5]) : 1e-10
s = 1 + sum(widths); m = s * (s - 1) ÷ 2
step = vcat(0, reduce(vcat, [fill(k, w) for (k, w) in enumerate(widths)]))
free = Int[]; q = 0
for i in 1:s, j in 1:i-1
    global q += 1
    step[j] < step[i] && push!(free, q)
end
append!(free, m+1:m+s)
# WEIGHT_A (env): weighted prefix problem as in psearch_w.jl (tables tablew_*.json with tree orders)
const WA = haskey(ENV, "WEIGHT_A") ? parse(Int, ENV["WEIGHT_A"]) : -1
d = JSON.parsefile(joinpath(TABDIR, (WA >= 0 ? "tablew" : "table") * "_s$(s)_p$(p)$(TABSUFFIX).json"))
levels = [Tuple(Vector{Int}(v) .+ 1 for v in L) for L in d["levels"]]
sel = Vector{Int}(d["selected"]) .+ 1; w = Float64.(d["gamma"]); ntab = d["n"]; nt = length(sel)
WA >= 0 && (w .= w .* [Float64(factorial(big(r + WA)) / factorial(big(r))) for r in Vector{Int}(d["order"])])
kind = Int[]; out = Int[]; lft = Int[]; rgt = Int[]
for (eo, ei, so, sl, sr) in levels
    append!(kind, zeros(Int, length(eo))); append!(out, eo); append!(lft, ei); append!(rgt, ones(Int, length(eo)))
    append!(kind, ones(Int, length(so))); append!(out, so); append!(lft, sl); append!(rgt, sr)
end
x = parse.(Float64, readlines(solfile)); @assert length(x) == m + s
P = zeros(s, ntab); dP = zeros(m, s, ntab); r = zeros(nt); J = zeros(nt, m + s); c0 = ones(nt)
for it in 1:iters
    resjac!(r, J, P, dP, x, s, kind, out, lft, rgt, sel, w, c0); res = norm(r); resmax = maximum(abs, r)
    F = svd(J[:, free]); rk = count(>(rtol * F.S[1]), F.S)
    dz = F.V[:, 1:rk] * ((F.U[:, 1:rk]' * r) ./ F.S[1:rk])
    lam = 1.0; x0 = copy(x); best = res
    for _ in 0:12
        x[free] .= x0[free] .- lam .* dz
        resjac!(r, J, P, dP, x, s, kind, out, lft, rgt, sel, w, c0)
        rn = norm(r)
        rn < res && (best = rn; break)
        lam /= 2
    end
    best >= res && (x .= x0)
    @printf("iter %2d  max|res| %.2e  2-norm %.3e -> %.3e  |dz| %.2e  lam %.3g  rank %d of %d  sv[rk] %.2e  max|x| %.3g\n",
            it, resmax, res, best, norm(dz), lam, rk, length(free), F.S[rk], maximum(abs, x))
    (best < 1e-14 || best >= res) && break
end
