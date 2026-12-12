# NonlinearSolve.jl LevenbergMarquardt() (project default solver) driven by EffB's own residual and Jacobian.
using NonlinearSolve
function lm_ns(fj, x0::Vector{Float64}; maxit=2000)
    r0, _ = fj(x0; wantJ=false)
    m = length(r0)
    f!(r, x, p) = (r .= fj(x; wantJ=false)[1]; nothing)
    jac!(J, x, p) = (J .= fj(x)[2]; nothing)
    nf = NonlinearFunction(f!; jac=jac!, resid_prototype=zeros(m))
    prob = NonlinearLeastSquaresProblem(nf, copy(x0))
    sol = solve(prob, LevenbergMarquardt(); maxiters=maxit, abstol=1e-15, reltol=1e-15)
    r, _ = fj(sol.u; wantJ=false)
    return sol.u, 0.5 * sum(abs2, r), sol.stats.nsteps
end
