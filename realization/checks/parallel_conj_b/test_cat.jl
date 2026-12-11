# Unit checks of cat.jl: exact GBS order, Jacobian against central differences (BigFloat), residual() vs resjac().
using LinearAlgebra, Random
include(joinpath(@__DIR__, "cat.jl"))
for (ns, widths, p) in (([2, 4, 6], [2, 2, 2, 2, 1], 6), ([2, 4, 6, 8], [3, 3, 2, 2, 2, 2, 2], 8))
    step, Aq, bq, ex = gbs_tableau(ns, widths; pad = false)
    d = exact_defects(Aq, bq, p + 1)
    println("GBS$ns defects: ", Float64.(d))
    @assert all(iszero, d[1:p]) && !iszero(d[p+1])
end
setprecision(BigFloat, 256)
step, Aq, bq, ex = gbs_tableau([2, 4, 6], [2, 2, 2, 2, 1]; pad = false)
P = Prob(6, length(bq), schedule_free(step))
rng = MersenneTwister(1)
z = BigFloat.(cvt.(BigFloat, pack(P, Aq, bq))) .+ BigFloat.(0.1 .* randn(rng, nunk(P)))
for mode in (:rel, :abs)
    r, J = resjac(P, z; mode = mode)
    @assert maximum(abs, r - residual(P, z; mode = mode)) < 1e-60
    h = big(10.0)^-30; err = 0.0
    for e in 1:nunk(P)
        zp = copy(z); zp[e] += h; zm = copy(z); zm[e] -= h
        fd = (residual(P, zp; mode = mode) - residual(P, zm; mode = mode)) / (2h)
        err = max(err, Float64(maximum(abs, fd - J[:, e])))
    end
    println("mode $mode: max |J - central difference| = $err, max|J| = ", Float64(maximum(abs, J)))
end
# Zp rank vs numerical rank at the exact GBS point
zq = pack(P, Aq, bq)
for pr in (2305843009213693951, 2147483647)
    PRIME[] = pr
    rz, Jz = resjac(P, Zp.(zq); mode = :abs); @assert all(iszero, rz)
    println("rank mod $pr: ", rank_modp(Jz))
end
r, J = resjac(P, cvt.(BigFloat, zq); mode = :abs)
S = svdvals(Float64.(J)); println("float64 singular values: ", S)
