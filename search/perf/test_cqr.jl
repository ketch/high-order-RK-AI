# Check CachedQRLS (cachedqr.jl) against NonlinearSolve's default least-squares solve: (1) single damped
# solves at random D; (2) LM iterates after a few steps, default vs cqr (same callbacks), and timing of
# whole solves. Usage: julia -t 1 --project=ENV test_cqr.jl DESIGN nstarts maxiters_timing
using LinearAlgebra; BLAS.set_num_threads(1)
using NonlinearSolve, Printf, Statistics, Random
include(joinpath(@__DIR__, "..", "structured_ns", "structured_ns.jl"))
include(joinpath(@__DIR__, "..", "..", "analysis", "eval_scaling", "trijac_slots.jl"))
include(joinpath(@__DIR__, "fastdz.jl"))
include(joinpath(@__DIR__, "cachedqr.jl"))
name = ARGS[1]; ns = parse(Int, ARGS[2]); mit = parse(Int, ARGS[3])
data = get(ENV, "SNS_DATA", joinpath(@__DIR__, "data"))
D = loaddesign(joinpath(data, "design_$(name).json"))
K = Kernel(joinpath(data, "table_s$(D.s)_p$(D.p).json"), D.s)
f!, j0!, nres, W = make_fj_fast(D, K, RevKernel2(K))
N = D.nparams
Z = parse.(Float64, reduce(hcat, split.(readlines(joinpath(data, "starts_$(name).txt")))))
jver = Ref(0); CQ = CQRState(jver, nres, N; check = true)
j! = counted_jac(j0!, jver)

# (1) single solves
rng = Xoshiro(7)
for k in 0:2
    z = Z[:, k+1]; J = j!(zeros(nres, N), z)
    for lam in (1e-8, 1e-2, 1e3)
        d = lam .* (1 .+ rand(rng, N)); b = vcat(randn(rng, nres), zeros(N)); A = vcat(J, Diagonal(sqrt.(d)))
        u0 = qr(A) \ b
        cache = init(LinearProblem(A, b), CachedQRLS(CQ)); u1 = solve!(cache).u
        @printf("single solve k=%d lambda=%.0e: rel diff %.2e  |u| %.2e  cond(J) %.2e\n", k, lam,
                norm(u1 - u0) / norm(u0), norm(u0), cond(J))
    end
end

# (2) iterates after a few steps and timing
mk(ls) = ls ? LevenbergMarquardt(; linsolve = CachedQRLS(CQ)) : LevenbergMarquardt()
cpu() = ccall(:clock, Clong, ()) / 1e6
function go(k, mi, ls)
    prob = NonlinearLeastSquaresProblem(NonlinearFunction(f!; jac = j!, resid_prototype = zeros(nres)), copy(Z[:, k+1]))
    t0 = cpu()
    sol = solve(prob, mk(ls); maxiters = mi, abstol = 1e-15, reltol = 1e-15)
    return sol, cpu() - t0
end
go(0, 3, false); go(0, 3, true)
println("iterates: k steps rel_diff(u) |r| default |r| cqr")
for k in 0:ns-1, mi in (1, 5, 20, 100)
    s0, _ = go(k, mi, false); s1, _ = go(k, mi, true)
    @printf("  %3d %4d %9.2e %10.3e %10.3e  (nsteps %d %d)\n", k, mi, norm(s1.u - s0.u) / norm(s0.u),
            norm(f!(zeros(nres), s0.u)), norm(f!(zeros(nres), s1.u)), s0.stats.nsteps, s1.stats.nsteps)
end
CQ.check = false
println("timing (maxiters $mit): k  default s/steps ms/step | cqr s/steps ms/step")
t = zeros(2, 2)
for k in 0:ns-1
    s0, t0 = go(k, mit, false); s1, t1 = go(k, mit, true)
    t .+= [t0 s0.stats.nsteps; t1 s1.stats.nsteps]
    @printf("  %3d  %7.3f %5d %6.3f | %7.3f %5d %6.3f\n", k, t0, s0.stats.nsteps, 1e3t0 / s0.stats.nsteps,
            t1, s1.stats.nsteps, 1e3t1 / s1.stats.nsteps)
end
@printf("ms/step: default %.3f  cqr %.3f  ratio %.3f; CachedQRLS factorizations %d, solves %d\n",
        1e3t[1, 1] / t[1, 2], 1e3t[2, 1] / t[2, 2], (t[1, 1] / t[1, 2]) / (t[2, 1] / t[2, 2]), CQ.nfact, CQ.nsolve)
