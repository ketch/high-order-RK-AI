# Random-start LM search on the c-free caterpillar system (cfree.jl), with relaxation filters.
# Usage: julia relax.jl p widths k0 k1 maxiters outdir [AMIN AMAX CMAX] [startkind] [seed]
#   ENV XIFREE=1, JORDAN=1: see cfree.jl. Log line: k success max_res maxcoef seconds retcode.
#   Points with max residual < 1e-6 are saved (one number per line, layout of cfree.jl unpack).
using LinearAlgebra; BLAS.set_num_threads(1)
using NonlinearSolve, ForwardDiff, Random, Printf
include(joinpath(@__DIR__, "cfree.jl"))
p = parse(Int, ARGS[1]); widths = parse.(Int, split(ARGS[2], ","))
k0, k1, maxiters = parse.(Int, ARGS[3:5]); outdir = ARGS[6]; mkpath(outdir)
AMIN = length(ARGS) >= 7 ? parse(Int, ARGS[7]) : 0
AMAX = length(ARGS) >= 8 ? parse(Int, ARGS[8]) : 99
CMAX = length(ARGS) >= 9 ? parse(Int, ARGS[9]) : 99
startkind = length(ARGS) >= 10 ? ARGS[10] : "nodes"
seed = length(ARGS) >= 11 ? parse(Int, ARGS[11]) : 1
xf = get(ENV, "XIFREE", "0") == "1"; jo = get(ENV, "JORDAN", "0") == "1"; cx = get(ENV, "COMPLEX", "0") == "1"
M = Model(p, widths; AMIN, AMAX, CMAX, xifree = xf, jordan = jo, block = get(ENV, "BLOCK", "0") == "1", xicv = get(ENV, "XICV", "0") == "1")
s = M.s; lev = M.lev; L = length(widths); nz0 = M.nz; nz = cx ? 2nz0 : nz0; nr = (cx ? 2 : 1) * length(M.keep)
r_(z) = cx ? resid_c(M, z) : resid(M, z)
f!(r, z, _) = (r .= r_(z); r)
j!(J, z, _) = (ForwardDiff.jacobian!(J, r_, z); J)
@printf("# p %d widths %s stages %d unknowns %d conditions %d (AMIN %d AMAX %d CMAX %d xifree %d jordan %d)\n",
        p, ARGS[2], s, nz, nr, AMIN, AMAX, CMAX, xf, jo)
tag = "p$(p)_w$(join(widths))_A$(AMIN)-$(min(AMAX,99))_C$(min(CMAX,99))_x$(Int(xf))j$(Int(jo))c$(Int(cx))r$(get(ENV, "REALC", "0"))b$(get(ENV, "BLOCK", "0"))v$(get(ENV, "XICV", "0"))_$(startkind)_s$(seed)"
logf = open(joinpath(outdir, "log_$tag.txt"), "a")
for k in k0:k1-1
    rng = MersenneTwister(hash((seed, k)))
    z = zeros(nz)
    if startkind == "nodes"
        cc = [(lev[i] - 1 + rand(rng)) / L for i in 1:s]
        z[1:s] .= cc; z[s+1:2s] .= 1/s .+ 0.3 .* randn(rng, s)
        for (q, (i, j)) in enumerate(M.apos)
            nlow = count(<(lev[i]), lev) + 1
            z[2s+q] = cc[i] / nlow + 0.3 * randn(rng)
        end
        o = 2s + length(M.apos)
        (xf || M.xicv) && (z[o+1:o+s] .= (M.xicv ? 1.0 : 1.0) .* (M.xicv ? ones(s) : cc) .* (1 .+ 0.1 .* randn(rng, s)); o += s)
        z[o+1:nz0] .= 0.1 .* randn(rng, nz0 - o)
        cx && (z[nz0+1:end] .= 0.3 .* randn(rng, nz0))
    else
        z .= 0.5 .* randn(rng, nz)
    end
    t0 = time()
    prob = NonlinearLeastSquaresProblem(NonlinearFunction(f!; jac = j!, resid_prototype = zeros(nr)), z)
    sol = solve(prob, LevenbergMarquardt(); maxiters = maxiters, abstol = 1e-14, reltol = 1e-14)
    r = r_(sol.u); mr = maximum(abs, r); mc = maximum(abs, sol.u)
    ok = mr < 1e-10 && mc < 1e4
    line = @sprintf("%d %d %.3e %.3e %.1f %s", k, ok, mr, mc, time() - t0, string(sol.retcode))
    println(line); println(logf, line); flush(logf); flush(stdout)
    if mr < 1e-6
        open(joinpath(outdir, "sol_$(tag)_k$(k).txt"), "w") do io
            for v in sol.u; println(io, v); end
        end
    end
end
close(logf)
