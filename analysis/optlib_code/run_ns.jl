# Usage: julia run_ns.jl ALG s p k0 k1  (ALG = lm | lmgeo | tr | gn)
using LinearAlgebra; BLAS.set_num_threads(1)
using NonlinearSolve, ForwardDiff
include("rkeval.jl")
alg, s, p, k0, k1 = ARGS[1], parse.(Int, ARGS[2:5])...
T = loadtab(s, p); X = loadstarts(s, p); m = length(T.sel)
f!(r, x, _) = residual!(r, T, x)
A = alg == "lm" ? LevenbergMarquardt() :
    alg == "lmnogeo" ? LevenbergMarquardt(; disable_geodesic = Val(true)) :
    alg == "lmnoreuse" ? LevenbergMarquardt(; jacobian_reuse = false) :
    alg == "lmnogeo_noreuse" ? LevenbergMarquardt(; disable_geodesic = Val(true), jacobian_reuse = false) :
    alg == "lmnouphill" ? LevenbergMarquardt(; b_uphill = 0.0, jacobian_reuse = false) :
    alg == "tr" ? TrustRegion() : GaussNewton()
function run(k)
    prob = NonlinearLeastSquaresProblem(NonlinearFunction(f!; resid_prototype = zeros(m)), copy(X[:, k+1]))
    t0 = time()
    sol = solve(prob, A; maxiters = 4000, abstol = 1e-15, reltol = 1e-15, show_trace = Val(false))
    dt = time() - t0
    x = sol.u; r = residual(T, x); mx = maximum(abs, r)
    st = sol.stats
    println("ns_$alg $s $p $k $(Int(mx < 1e-10)) $(round(mx, sigdigits=4)) $(round(maximum(abs, x), sigdigits=3)) $(st.nsteps) $(round(dt, digits=2)) $(sol.retcode),nf=$(st.nf),njacs=$(st.njacs)")
    mx < 1e-10 && (mkpath("sols"); open("sols/ns_$(alg)_s$(s)_p$(p)_k$(k).txt", "w") do io; foreach(v -> println(io, repr(v)), x); end)
    flush(stdout)
end
run(k0)
for k in k0:k1-1; run(k); end
