# Statistical profile of one NonlinearSolve LM (geodesic) solve with the fast callbacks: where does the
# time outside f! and j! go? Usage: julia -t 1 --project=ENV profile_ns.jl DESIGN k maxiters [cqr]
using LinearAlgebra; BLAS.set_num_threads(1)
using NonlinearSolve, Profile, Printf
include(joinpath(@__DIR__, "..", "structured_ns", "structured_ns.jl"))
include(joinpath(@__DIR__, "..", "..", "analysis", "eval_scaling", "trijac_slots.jl"))
include(joinpath(@__DIR__, "fastdz.jl"))
name = ARGS[1]; k = parse(Int, ARGS[2]); maxiters = parse(Int, ARGS[3])
data = get(ENV, "SNS_DATA", joinpath(@__DIR__, "data"))
D = loaddesign(joinpath(data, "design_$(name).json"))
K = Kernel(joinpath(data, "table_s$(D.s)_p$(D.p).json"), D.s)
f!, j!, nres, W = make_fj_fast(D, K, RevKernel2(K))
usecqr = length(ARGS) >= 4 && ARGS[4] == "cqr"
if usecqr
    include(joinpath(@__DIR__, "cachedqr.jl"))
    jver = Ref(0); CQ = CQRState(jver, nres, D.nparams); j! = counted_jac(j!, jver)
end
Z = parse.(Float64, reduce(hcat, split.(readlines(joinpath(data, "starts_$(name).txt")))))
prob = NonlinearLeastSquaresProblem(NonlinearFunction(f!; jac = j!, resid_prototype = zeros(nres)), copy(Z[:, k+1]))
A = usecqr ? LevenbergMarquardt(; linsolve = CachedQRLS(CQ)) : LevenbergMarquardt()
solve(prob, A; maxiters = 5, abstol = 1e-15, reltol = 1e-15)
Profile.init(n = 10^7, delay = 0.0005)
@profile sol = solve(prob, A; maxiters = maxiters, abstol = 1e-15, reltol = 1e-15)
println("steps $(sol.stats.nsteps) retcode $(sol.retcode)")
Profile.print(IOContext(stdout, :displaysize => (400, 250)); format = :flat, sortedby = :count, mincount = 40, noisefloor = 1.0)
println("\n==== tree (mincount 100)")
Profile.print(IOContext(stdout, :displaysize => (400, 250)); format = :tree, mincount = 100, maxdepth = 60, noisefloor = 2.0)
