# Generic-type check: refine a Float64 (9,7) solution in BigFloat (256 bits) with NonlinearSolve.
using LinearAlgebra; BLAS.set_num_threads(1)
using NonlinearSolve, ForwardDiff
include("rkeval.jl")
T = loadtab(9, 7); m = length(T.sel)
x64 = parse.(Float64, readlines("sols/ns_lmnoreuse_s9_p7_k34.txt"))
f!(r, x, _) = residual!(r, T, x)
setprecision(BigFloat, 256)
println("start maxres (BigFloat eval) = ", Float64(maximum(abs, residual(T, BigFloat.(x64)))))
for (name, alg) in [("GaussNewton", GaussNewton()), ("LevenbergMarquardt", LevenbergMarquardt()),
                    ("LevenbergMarquardt", LevenbergMarquardt())]
    try
        pb = NonlinearLeastSquaresProblem(NonlinearFunction(f!; resid_prototype = zeros(BigFloat, m)), BigFloat.(x64))
        t0 = time()
        sb = solve(pb, alg; maxiters = 100, abstol = big"1e-70", reltol = big"1e-70")
        println("BigFloat $name: maxres = ", Float64(maximum(abs, residual(T, sb.u))), " retcode=", sb.retcode,
                " steps=", sb.stats.nsteps, " step size=", Float64(maximum(abs, sb.u .- x64)), " t=", round(time()-t0, digits=2))
    catch e
        println("BigFloat $name: ERROR ", sprint(showerror, e)[1:min(400, end)])
    end
end
