# Usage: julia run_lso.jl ALG s p k0 k1   (ALG = lm | dogleg)
using LinearAlgebra; BLAS.set_num_threads(1)
using LeastSquaresOptim, ForwardDiff
include("rkeval.jl")
alg, s, p, k0, k1 = ARGS[1], parse.(Int, ARGS[2:5])...
BND = length(ARGS) > 5 ? parse(Float64, ARGS[6]) : Inf
T = loadtab(s, p); X = loadstarts(s, p); m = length(T.sel)
f!(r, x) = residual!(r, T, x)
cfg = ForwardDiff.JacobianConfig(f!, zeros(m), X[:, 1])
g!(J, x) = ForwardDiff.jacobian!(J, f!, zeros(m), x, cfg)
A = alg == "lm" ? LevenbergMarquardt() : Dogleg()
function run(k)
    x0 = clamp.(copy(X[:, k+1]), -0.999BND, 0.999BND)
    t0 = time()
    res = optimize!(LeastSquaresProblem(x = x0, f! = f!, g! = g!, output_length = m), A;
                    iterations = 4000, lower = fill(-BND, length(x0)), upper = fill(BND, length(x0)), x_tol = 1e-15, f_tol = 1e-15, g_tol = 1e-15)
    dt = time() - t0
    x = res.minimizer; r = residual(T, x); mx = maximum(abs, r)
    println("lso_$(alg)_B$(BND) $s $p $k $(Int(mx < 1e-10)) $(round(mx, sigdigits=4)) $(round(maximum(abs, x), sigdigits=3)) $(res.iterations) $(round(dt, digits=2)) f=$(res.f_calls),g=$(res.g_calls)")
    flush(stdout)
end
run(k0)  # warm-up (compilation), repeated below
for k in k0:k1-1; run(k); end
