# Singular values of the Jacobian of the caterpillar residuals in Float64x4 (about 64 digits) at a point given as a
# start file (x layout); prints log10 of all singular values in groups and the largest gaps.
# Usage: julia --project=ENV_MF xspectrum.jl p widths file
using LinearAlgebra, Printf, MultiFloats, GenericLinearAlgebra
include(joinpath(@__DIR__, "lincond.jl"))
p = parse(Int, ARGS[1]); widths = parse.(Int, split(ARGS[2], ","))
s, step, free = schedule_free(widths); L = LinCond(p, s, free)
z = Float64x4.(x_to_z(L, parse.(Float64, readlines(ARGS[3]))))
r = zeros(Float64x4, ncond(L)); J = zeros(Float64x4, ncond(L), nunk(L)); resjac!(r, J, L, z)
println("max|r| ", Float64(maximum(abs, r)))
t0 = time(); S = Float64.(svdvals(J)); println("svd time ", round(time() - t0), " s")
ls = log10.(max.(S, 1e-80)); n = length(S)
println("n = $n, S1 = ", S[1])
println("log10 S every 10th: ", join([@sprintf("%.1f", ls[i]) for i in 1:10:n], " "))
gaps = sort([(ls[i] - ls[i+1], i) for i in 1:n-1], rev = true)
println("largest gaps (decades@index): ", join([@sprintf("%.1f@%d", g, i) for (g, i) in gaps[1:6]], " "))
for thr in (1e-8, 1e-12, 1e-16, 1e-20, 1e-30, 1e-40)
    println("  #S > $(thr) S1: ", count(>(thr * S[1]), S))
end
