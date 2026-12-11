# Singular values of the Jacobian (free unknowns) of the caterpillar residuals at float64 points (lsearch.jl files).
# Usage: julia spectrum.jl p widths file [file ...]; prints log10 of the singular values in groups, and the largest gaps.
using LinearAlgebra, Printf
include(joinpath(@__DIR__, "lincond.jl"))
p = parse(Int, ARGS[1]); widths = parse.(Int, split(ARGS[2], ","))
s, step, free = schedule_free(widths); L = LinCond(p, s, free)
for f in ARGS[3:end]
    z = x_to_z(L, parse.(Float64, readlines(f)))
    r = zeros(ncond(L)); J = zeros(ncond(L), nunk(L)); resjac!(r, J, L, z)
    S = svdvals(J); ls = log10.(max.(S, 1e-300))
    gaps = [(ls[i] - ls[i+1], i) for i in 1:length(S)-1]; sort!(gaps, rev = true)
    println(basename(f), ": max|r| ", @sprintf("%.2e", maximum(abs, r)), "  n = ", length(S), "  S1 = ", @sprintf("%.2e", S[1]))
    println("  largest gaps (decades, after index): ", join([@sprintf("%.1f@%d", g, i) for (g, i) in gaps[1:6]], " "))
    println("  log10 S at every 20th index: ", join([@sprintf("%.1f", ls[i]) for i in 1:20:length(S)], " "))
end
