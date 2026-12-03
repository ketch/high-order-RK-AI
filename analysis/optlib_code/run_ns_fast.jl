# NonlinearSolve LM (geodesic acceleration, defaults) with the triangular hand-written Jacobian kernel.
# Usage: julia run_ns_fast.jl ALG s p k0 k1   (ALG = lm | lmnogeo)
using LinearAlgebra; BLAS.set_num_threads(1)
using NonlinearSolve
include("rkeval.jl"); include("trijac_kernel.jl")
alg, s, p, k0, k1 = ARGS[1], parse.(Int, ARGS[2:5])...
T = loadtab(s, p); X = loadstarts(s, p); nt = length(T.sel); m = s * (s - 1) ÷ 2
kind = Int[]; out = Int[]; lft = Int[]; rgt = Int[]
for (eo, ei, so, sl, sr) in T.levels
    append!(kind, zeros(Int, length(eo))); append!(out, eo); append!(lft, ei); append!(rgt, ones(Int, length(eo)))
    append!(kind, ones(Int, length(so))); append!(out, so); append!(lft, sl); append!(rgt, sr)
end
P = zeros(s, T.n); dP = zeros(m, s, T.n); rbuf = zeros(nt); c0 = ones(nt)
Jscr = zeros(nt, m + s)
f!(r, x, _) = (resjac!(r, Jscr, P, dP, x, s, kind, out, lft, rgt, T.sel, T.w, c0); r)
j!(J, x, _) = (resjac!(rbuf, J, P, dP, x, s, kind, out, lft, rgt, T.sel, T.w, c0); J)
# check against generic evaluator + ForwardDiff-free residual
x = X[:, 1]; r1 = f!(zeros(nt), x, nothing); r2 = residual(T, x)
@assert maximum(abs, r1 .- r2) < 1e-12 * (1 + maximum(abs, r2))
A = alg == "lm" ? LevenbergMarquardt() : LevenbergMarquardt(; disable_geodesic = Val(true))
function run(k)
    prob = NonlinearLeastSquaresProblem(NonlinearFunction(f!; jac = j!, resid_prototype = zeros(nt)), copy(X[:, k+1]))
    t0 = time()
    sol = solve(prob, A; maxiters = 4000, abstol = 1e-15, reltol = 1e-15)
    dt = time() - t0
    x = sol.u; r = residual(T, x); mx = maximum(abs, r)
    println("nsfast_$alg $s $p $k $(Int(mx < 1e-10)) $(round(mx, sigdigits=4)) $(round(maximum(abs, x), sigdigits=3)) $(sol.stats.nsteps) $(round(dt, digits=2)) $(sol.retcode),nf=$(sol.stats.nf),njacs=$(sol.stats.njacs)")
    flush(stdout)
end
run(k0)
for k in k0:k1-1; run(k); end
