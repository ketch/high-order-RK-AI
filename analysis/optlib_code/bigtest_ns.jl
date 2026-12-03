# Does NonlinearSolve's LM / GaussNewton run in BigFloat? Refine a Float64 (7,6) solution to 256 bits.
using LinearAlgebra; BLAS.set_num_threads(1)
using NonlinearSolve, ForwardDiff
include("rkeval.jl")
T = loadtab(7, 6); X = loadstarts(7, 6); m = length(T.sel)
f!(r, x, _) = residual!(r, T, x)
prob = NonlinearLeastSquaresProblem(NonlinearFunction(f!; resid_prototype = zeros(m)), X[:, 2])  # start k=1
sol = solve(prob, LevenbergMarquardt(); maxiters = 4000, abstol = 1e-15, reltol = 1e-15)
println("Float64: maxres = ", maximum(abs, residual(T, sol.u)))
setprecision(BigFloat, 256)
for (name, alg) in [("GaussNewton", GaussNewton()), ("LevenbergMarquardt", LevenbergMarquardt())]
    try
        xb = BigFloat.(sol.u)
        pb = NonlinearLeastSquaresProblem(NonlinearFunction(f!; resid_prototype = zeros(BigFloat, m)), xb)
        t0 = time()
        sb = solve(pb, alg; maxiters = 50, abstol = big"1e-70", reltol = big"1e-70")
        println("BigFloat $name: maxres = ", Float64(maximum(abs, residual(T, sb.u))), " retcode=", sb.retcode, " steps=", sb.stats.nsteps, " t=", round(time()-t0, digits=2))
        t0 = time()
        sb = solve(pb, alg; maxiters = 50, abstol = big"1e-70", reltol = big"1e-70")
        println("  (2nd call t=", round(time()-t0, digits=2), ")")
    catch e
        println("BigFloat $name: ERROR ", sprint(showerror, e)[1:min(300, end)])
    end
end
