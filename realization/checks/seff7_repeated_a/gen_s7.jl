# gen_s7.jl (check A of seff7_repeated, 2026-12-12): eo7r.jl at s = 7 for every pair and mode searched (20 full,
# 18 d1), real and complex: random unknowns z (as in the search: scale 0.5, beta scale 0.3) -> tableau; report
# |c_i - c_j|, upper part of A, D(1) defect, |sum b - 1|, |c_7 - 1| (mode d1), number of unknowns; write A, b, beta and
# the 85 residual rows to pert7/ for the row-by-row comparison with the own code (cmp_rows.py).
# Usage: julia gen_s7.jl EO7R_DIR TABS_s7p7.json
include(joinpath(ARGS[1], "eo7r.jl"))
using Printf, Random, LinearAlgebra
setprecision(BigFloat, 256)
Tb = load(ARGS[2]); s = Tb.s; D = JSON.parsefile(ARGS[2])
br(x) = replace(x, "(" => "[", ")" => "]", "," => "", " " => "")
rng = MersenneTwister(11)
mkpath("pert7")
for cplx in (false, true), mode in (:full, :d1), ri in 1:s-1, rj in ri+1:s
    (ri, rj) == (1, 2) && continue
    mode == :d1 && rj == s && !(2 <= ri <= s - 2) && continue
    T = cplx ? Complex{BigFloat} : BigFloat
    cfg = Cfg(mode = mode, ri = ri, rj = rj)
    nAb = nAbpar(s, cfg); nz = nAb + length(Tb.btrees)
    rn() = cplx ? complex(BigFloat(randn(rng)), BigFloat(0.3 * randn(rng))) : BigFloat(randn(rng))
    z = T[q <= nAb ? 0.5 * rn() : 0.3 * rn() for q in 1:nz]
    A, b, k = tableau(z, s, cfg)
    @assert k == nAb
    c = vec(sum(A, dims = 2))
    d1 = maximum(abs, transpose(b) * (A + Diagonal(c) - I))
    r = zeros(T, length(Tb.tm)); resid!(r, z, Tb, cfg)
    z2 = zfromtab(A, b, s, cfg)
    @printf("s7 %s %s rep %d,%d: unknowns A,b %d; |c_i - c_j| %.1e; upper A %.0e; D(1) %.1e; |sum b - 1| %.1e; |c_7 - 1| %.1e; roundtrip %.1e\n",
            cplx ? "complex" : "real", mode, ri, rj, nAb, Float64(abs(c[ri] - c[rj])), Float64(maximum(abs, triu(A))), Float64(d1),
            Float64(abs(sum(b) - 1)), Float64(abs(c[s] - 1)), Float64(maximum(abs, z2 - z[1:nAb])))
    fmt(x) = cplx ? string(real(x)) * " " * string(imag(x)) : string(x)
    open("pert7/s7_$(cplx ? "c" : "r")_$(mode)_$(ri)$(rj).txt", "w") do io
        println(io, "# random point of eo7r.jl s = 7 mode $mode; repeated node c_$ri = c_$rj")
        for i in 2:s, j in 1:i-1
            println(io, "a $i $j ", fmt(A[i, j]))
        end
        for i in 1:s
            println(io, "b $i ", fmt(b[i]))
        end
        for (q, t) in enumerate(Tb.btrees)
            println(io, "beta ", br(D["trees"][t]), " ", fmt(z[nAb+q]))
        end
        for (q, row) in enumerate(D["rows"])
            println(io, "row ", br(D["trees"][row["tree"]]), " ", row["gam"], " ", fmt(r[q]))
        end
    end
end
