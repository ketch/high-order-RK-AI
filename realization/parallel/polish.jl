# Polish a float64 solution of psearch.jl in BigFloat arithmetic (Gauss-Newton with column-pivoted QR on the
# free entries of the schedule mask; the residual and Jacobian come from the same triangular kernel, generic
# in the number type), and write the tableau as lines "a i j value" / "b i value".
# Usage: julia --project=ENV polish.jl p widths solfile outfile [BITS] [ITERS]
# Fails (error) unless the final max |weighted residual| is below 10^(-0.8 * decimal digits).
using LinearAlgebra, JSON, Printf
const KERNEL = get(ENV, "TRIJAC", joinpath(@__DIR__, "..", "..", "search", "reduced_ns", "trijac_kernel.jl"))
include(KERNEL)
const TABDIR = get(ENV, "TABDIR", joinpath(@__DIR__, "tables"))
const TABSUFFIX = get(ENV, "TABSUFFIX", "")
p = parse(Int, ARGS[1]); widths = parse.(Int, split(ARGS[2], ",")); solfile = ARGS[3]; outfile = ARGS[4]
bits = length(ARGS) >= 5 ? parse(Int, ARGS[5]) : 320
iters = length(ARGS) >= 6 ? parse(Int, ARGS[6]) : 40
setprecision(BigFloat, bits)
s = 1 + sum(widths); m = s * (s - 1) ÷ 2
step = vcat(0, reduce(vcat, [fill(k, w) for (k, w) in enumerate(widths)]))
free = Int[]; q = 0
for i in 1:s, j in 1:i-1
    global q += 1
    step[j] < step[i] && push!(free, q)
end
append!(free, m+1:m+s)
d = JSON.parsefile(joinpath(TABDIR, "table_s$(s)_p$(p)$(TABSUFFIX).json"))
levels = [Tuple(Vector{Int}(v) .+ 1 for v in L) for L in d["levels"]]
sel = Vector{Int}(d["selected"]) .+ 1; w = BigFloat.(d["gamma"]); ntab = d["n"]; nt = length(sel)
kind = Int[]; out = Int[]; lft = Int[]; rgt = Int[]
for (eo, ei, so, sl, sr) in levels
    append!(kind, zeros(Int, length(eo))); append!(out, eo); append!(lft, ei); append!(rgt, ones(Int, length(eo)))
    append!(kind, ones(Int, length(so))); append!(out, so); append!(lft, sl); append!(rgt, sr)
end
x0 = parse.(Float64, readlines(solfile)); @assert length(x0) == m + s
@assert all(x0[setdiff(1:m+s, free)] .== 0) "solution violates the schedule mask"
x = BigFloat.(x0)
P = zeros(BigFloat, s, ntab); dP = zeros(BigFloat, m, s, ntab); r = zeros(BigFloat, nt); J = zeros(BigFloat, nt, m + s)
c0 = ones(BigFloat, nt)
digits10 = bits * log10(2)
res = BigFloat(Inf)
for it in 1:iters
    resjac!(r, J, P, dP, x, s, kind, out, lft, rgt, sel, w, c0)
    global res = maximum(abs, r)
    @printf("iter %d max|res| %.3e\n", it, Float64(res))
    res < BigFloat(10)^(-0.9 * digits10) && break
    # truncated column-pivoted QR: the solution sets are often positive-dimensional, so J is rank deficient; use
    # only the pivot columns with |R_kk| > tau |R_11| (a basic solution of the linearized system). Try
    # tau = 1e-25, 1e-15, 1e-10, 1e-6 in this order, each with step halving (lam = 1, 1/2, ..., 1/1024), and take
    # the first step that halves the max residual; otherwise the best decrease found; stop if there is none.
    F = qr(J[:, free], ColumnNorm())
    dR = abs.(diag(F.R)); Qr = F.Q' * r
    xold = copy(x); bestres = res; bestx = copy(x); done = false
    for tau in (BigFloat(10)^-25, BigFloat(10)^-15, BigFloat(10)^-10, BigFloat(10)^-6)
        rk = count(>(tau * dR[1]), dR)
        dz = zeros(BigFloat, length(free))
        dz[F.p[1:rk]] .= UpperTriangular(F.R[1:rk, 1:rk]) \ Qr[1:rk]
        lam = BigFloat(1)
        for _ in 0:10
            x[free] .= xold[free] .- lam .* dz
            resjac!(r, J, P, dP, x, s, kind, out, lft, rgt, sel, w, c0)
            rn = maximum(abs, r)
            if rn < bestres
                bestres = rn; bestx .= x
            end
            if rn < res / 2
                done = true; break
            end
            lam /= 2
        end
        done && break
    end
    x .= bestx
    if bestres >= res
        println("no decrease; stop"); break
    end
end
resjac!(r, J, P, dP, x, s, kind, out, lft, rgt, sel, w, c0); res = maximum(abs, r)
@assert res < BigFloat(10)^(-0.8 * digits10) "polishing failed: max residual $(Float64(res))"
sv = svdvals(Float64.(J[:, free]))
rank_tol = 1e-10 * sv[1]
println("final max|res| ", Float64(res), "; Jacobian (free columns, float64) numerical rank ", count(>(rank_tol), sv), " of ", length(free),
        "; smallest singular values ", round.(sv[end-min(4, length(sv)-1):end], sigdigits = 3))
A = zeros(BigFloat, s, s); q = 0
for i in 1:s, j in 1:i-1
    global q += 1; A[i, j] = x[q]
end
b = x[m+1:m+s]
# levels from the dependency graph (exact zeros only: the mask entries are exactly zero)
lev = zeros(Int, s)
for i in 2:s
    lev[i] = maximum([lev[j] + 1 for j in 1:i-1 if A[i, j] != 0]; init = 0)
end
sizes = [count(==(l), lev) for l in 0:maximum(lev)]
ndig = floor(Int, 0.8 * digits10)
fmt = Printf.Format("%.$(ndig - 1)e")
open(outfile, "w") do io
    println(io, "# explicit RK, $s stages, $(TABSUFFIX == "_lin" ? "linear order $p (all $nt caterpillar trees of order <= $p; NOT tested for classical order)" : "classical order $p (all $nt trees of order <= $p)"), depth $(maximum(lev)+1); levels $(lev)")
    println(io, "# level sizes $(sizes); schedule widths (steps 1..$(p-1)) $(widths); runs in $p steps on $(maximum(widths)) processors")
    println(io, "# max |gamma(t) b.Phi(t) - 1| over trees of order <= $p after BigFloat Gauss-Newton ($bits bits): $(@sprintf("%.2e", Float64(res)))")
    println(io, "# source: realization/parallel/psearch.jl + polish.jl, from $(basename(solfile)); max |a_ij| $(@sprintf("%.3g", Float64(maximum(abs, A)))), max |b_i| $(@sprintf("%.3g", Float64(maximum(abs, b))))")
    for i in 2:s, j in 1:i-1
        A[i, j] != 0 && println(io, "a $i $j ", Printf.format(fmt, A[i, j]))
    end
    for i in 1:s
        println(io, "b $i ", Printf.format(fmt, b[i]))
    end
end
println("levels ", lev, " sizes ", sizes, " -> ", outfile)
