# Singular values of the order-12 Jacobian (rel mode, ctl problem: GBS(2,...,12) layout on 4,4,4,3,...,3) at points
# given as z files, in Float64x2 or Float64x4; also the rounding amplification max_w E_w (see evalcond.jl) and the
# distance from the exact GBS point. Usage: julia xspec.jl PREC file1 file2 ...
using LinearAlgebra, GenericLinearAlgebra, MultiFloats, Printf
include(joinpath(@__DIR__, "cat.jl"))
prec = parse(Int, ARGS[1]); T = prec == 2 ? Float64x2 : Float64x4
setprecision(BigFloat, 512)
step, Aq, bq, _ = gbs_tableau([2, 4, 6, 8, 10, 12], [4, 4, 4, 3, 3, 3, 3, 3, 3, 3, 3]; tie = :early, pad = false)
P = Prob(12, length(bq), schedule_free(step)); zg = cvt.(BigFloat, pack(P, Aq, bq))
function ampl(P, z)
    A, b = unpack(P, Float64.(z)); s = P.s; Aa = abs.(A); ba = abs.(b); ca = Aa * ones(s); best = 0.0
    for (q, w) in enumerate(P.W)
        v = ones(s)
        for k in length(w):-1:1
            v = w[k] == 1 ? Aa * v : ca .* v
        end
        best = max(best, dot(ba, v) / Float64(P.tgt[q]))
    end
    best
end
for fn in ARGS[2:end]
    z = [T(parse(BigFloat, l)) for l in eachline(fn) if !isempty(strip(l))]
    r, J = resjac(P, z)
    S = svdvals(J); ls = Float64.(log10.(max.(S, T(1e-300)))); l1 = ls[1]; n = length(S)
    gaps = sort([(ls[i] - ls[i+1], i) for i in 1:n-1], rev = true)
    println("== $fn ($T): max|r| = ", @sprintf("%.2e", Float64(maximum(abs, r))), ", max|z| = ",
            @sprintf("%.2f", Float64(maximum(abs, z))), ", max|z - zGBS| = ", @sprintf("%.2e", Float64(maximum(abs, BigFloat.(z) - zg))),
            ", max_w E_w = ", @sprintf("%.2e", ampl(P, z)))
    println("  log10(S_k/S1) every 10th: ", join([@sprintf("%.1f", ls[i] - l1) for i in 1:10:n], " "))
    println("  largest gaps: ", join([@sprintf("%.1f@%d(%.1f)", g, i, ls[i] - l1) for (g, i) in gaps[1:5]], " "))
    println("  #S > 1e-k S1 for k = 8, 12, 14, 16, 20, 25: ", join([count(>(l1 - t), ls) for t in (8, 12, 14, 16, 20, 25)], " "))
    flush(stdout)
end
