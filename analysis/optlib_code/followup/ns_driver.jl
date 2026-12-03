# NonlinearSolve.jl LevenbergMarquardt on shared random starts, with the triangular Jacobian kernel.
# Usage: julia -t 1 --project=<env> ns_driver.jl ALG s p k0 k1 outdir
#   ALG = geo   : LevenbergMarquardt() defaults (geodesic acceleration ON)
#         nogeo : LevenbergMarquardt(; disable_geodesic = Val(true))
# Starts k0..k1-1 (0-based) from data/starts_s{s}_p{p}.txt. One log line per start:
#   arm s p k success maxres maxcoef nsteps seconds retcode,nf,njacs
# Every start with maxres < 1e-10 is saved to outdir/sol_ALG_s{s}_p{p}_k{k}.txt (one coefficient per line).
using LinearAlgebra; BLAS.set_num_threads(1)
using NonlinearSolve
include(joinpath(@__DIR__, "rkeval.jl")); include(joinpath(@__DIR__, "trijac_kernel.jl"))
alg = ARGS[1]; s, p, k0, k1 = parse.(Int, ARGS[2:5]); outdir = ARGS[6]; mkpath(outdir)
T = loadtab(s, p); X = loadstarts(s, p); nt = length(T.sel); m = s * (s - 1) ÷ 2
kind = Int[]; out = Int[]; lft = Int[]; rgt = Int[]
for (eo, ei, so, sl, sr) in T.levels
    append!(kind, zeros(Int, length(eo))); append!(out, eo); append!(lft, ei); append!(rgt, ones(Int, length(eo)))
    append!(kind, ones(Int, length(so))); append!(out, so); append!(lft, sl); append!(rgt, sr)
end
P = zeros(s, T.n); dP = zeros(m, s, T.n); rbuf = zeros(nt); c0 = ones(nt); Jscr = zeros(nt, m + s)
f!(r, x, _) = (resjac!(r, Jscr, P, dP, x, s, kind, out, lft, rgt, T.sel, T.w, c0); r)
j!(J, x, _) = (resjac!(rbuf, J, P, dP, x, s, kind, out, lft, rgt, T.sel, T.w, c0); J)
let x = X[:, 1], r1 = f!(zeros(nt), x, nothing), r2 = residual(T, x)
    @assert maximum(abs, r1 .- r2) < 1e-12 * (1 + maximum(abs, r2)) "kernel and generic residual disagree"
end
A = alg == "geo" ? LevenbergMarquardt() :
    alg == "nogeo" ? LevenbergMarquardt(; disable_geodesic = Val(true)) : error("unknown ALG $alg")
log = open(joinpath(outdir, "log_$(alg)_s$(s)_p$(p)_k$(k0)-$(k1).txt"), "a")
function run(k; record = true)
    prob = NonlinearLeastSquaresProblem(NonlinearFunction(f!; jac = j!, resid_prototype = zeros(nt)), copy(X[:, k+1]))
    t0 = time()
    sol = solve(prob, A; maxiters = 4000, abstol = 1e-15, reltol = 1e-15)
    dt = time() - t0
    x = sol.u; r = residual(T, x); mx = maximum(abs, r)
    record || return
    println(log, "$alg $s $p $k $(Int(mx < 1e-10)) $(round(mx, sigdigits=4)) $(round(maximum(abs, x), sigdigits=3)) $(sol.stats.nsteps) $(round(dt, digits=2)) $(sol.retcode),nf=$(sol.stats.nf),njacs=$(sol.stats.njacs)")
    flush(log)
    if mx < 1e-10
        open(joinpath(outdir, "sol_$(alg)_s$(s)_p$(p)_k$(k).txt"), "w") do io
            foreach(v -> println(io, repr(v)), x)
        end
    end
end
run(k0; record = false)   # compilation warm-up, not logged
for k in k0:k1-1; run(k); end
close(log)
