# Checker A (seff7_search): evaluate the author's eo7.jl residual (resid!, tableau) on test points, for comparison
# with the independent Python code fo_check.py. The author's file is loaded unchanged except that the `using` line is
# reduced to the packages that resid!/tableau need (no ForwardDiff/NonlinearSolve on the laptop).
# Usage: julia --project=ENV eval_eo7.jl EO7_JL TABDIR ZSTORED OUT.json
using JSON, LinearAlgebra, Random, Printf
src = read(ARGS[1], String)
src2 = replace(src, "using JSON, LinearAlgebra, ForwardDiff, NonlinearSolve, Random, Printf" => "")
@assert src2 != src "using line not found"
include_string(Main, src2)

tabdir = ARGS[2]
cases = Any[]
rng = MersenneTwister(20261212)

function runcase(name, tabfile, mode, cplx; delta = 0.0, R = 0.0, zgiven = nothing)
    Tb = load(joinpath(tabdir, tabfile)); s = Tb.s
    cfg = Cfg(mode = mode, delta = delta, R = R)
    nAb = nAbpar(s, cfg); nz = nAb + length(Tb.btrees)
    z = if zgiven !== nothing
        zgiven
    elseif cplx
        complex.(0.7 .* randn(rng, nz), 0.4 .* randn(rng, nz))
    else
        0.7 .* randn(rng, nz)
    end
    nr = length(Tb.tm) + npen(s, cfg)
    r = zeros(eltype(z), nr)
    resid!(r, z, Tb, cfg)
    A, b, _ = tableau(z, s, cfg)
    be = z[nAb+1:end]
    enc(x) = cplx ? [[real(v), imag(v)] for v in x] : collect(x)
    push!(cases, Dict("name" => name, "tab" => tabfile, "mode" => string(mode), "cplx" => cplx, "delta" => delta, "R" => R,
                      "A" => [enc(A[i, :]) for i in 1:s], "b" => enc(b), "beta" => enc(be),
                      "btrees" => Tb.btrees, "resid" => enc(r), "nE" => length(Tb.tm)))
end

for (tab, nm) in (("s7p7.json", "77"), ("s8p7.json", "87"))
    for mode in (:full, :d1), cplx in (false, true), rep in 1:2
        runcase("rand$(nm)_$(mode)_$(cplx ? "cx" : "re")_$rep", tab, mode, cplx)
    end
end
# penalty rows: gaps and coefficients of a random tableau against delta = 0.3, R = 0.8
runcase("pen77_full", "s7p7.json", :full, false; delta = 0.3, R = 0.8)
runcase("pen77_d1_cx", "s7p7.json", :d1, true; delta = 0.3, R = 0.8)
# stored (8,7) method (z vector from make_starts.py ... z: A strict lower, b, beta), full mode
zs = [parse(Float64, l) for l in readlines(ARGS[3]) if !isempty(strip(l))]
runcase("stored87_full", "s8p7.json", :full, false; zgiven = zs)
# same method in mode d1 (a_81 dropped from z, b recomputed from A by D(1))
s = 8; nA = s * (s - 1) ÷ 2
idx = Int[]; k = 0
for i in 2:s, j in 1:i-1
    global k += 1
    (i == s && j == 1) || push!(idx, k)
end
runcase("stored87_d1", "s8p7.json", :d1, false; zgiven = vcat(zs[idx], zs[nA+s+1:end]))
open(ARGS[4], "w") do io
    JSON.print(io, cases)
end
println("wrote ", length(cases), " cases")
