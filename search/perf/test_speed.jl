# CPU time per LM step of several code variants, interleaved in one process so that machine load affects
# all arms alike. Each arm runs NonlinearSolve LM (geodesic) from the same starts with maxiters M; the arms'
# paths agree to rounding for many steps, so the step counts are nearly equal.
# Usage: julia -t 1 --project=ENV test_speed.jl DESIGN nstarts M rounds
# Arms: old = make_fj with RevKernel2 + default linear solver (production "rev"); fast = fastdz.jl;
# fast+cqr = fastdz + CachedQRLS; fast+cqr+copy = also fastcopy.jl; +blk = blocked JT'*Dzx.
using LinearAlgebra; BLAS.set_num_threads(1)
using NonlinearSolve, Printf, Statistics
include(joinpath(@__DIR__, "..", "structured_ns", "structured_ns.jl"))
include(joinpath(@__DIR__, "..", "..", "analysis", "eval_scaling", "trijac_slots.jl"))
include(joinpath(@__DIR__, "fastdz.jl"))
include(joinpath(@__DIR__, "cachedqr.jl"))
include(joinpath(@__DIR__, "fastcopy.jl"))
name = ARGS[1]; ns, M, rounds = parse.(Int, ARGS[2:4])
data = get(ENV, "SNS_DATA", joinpath(@__DIR__, "data"))
D = loaddesign(joinpath(data, "design_$(name).json"))
K = Kernel(joinpath(data, "table_s$(D.s)_p$(D.p).json"), D.s)
RK = RevKernel2(K)
f0!, j0!, nres = make_fj(D, K; RK = RK)
f1!, j1!, _, W = make_fj_fast(D, K, RK)
f2!, j2!, _, W2, G2 = make_fj_fast(D, K, RevKernel2(K); blocked = true)
N = D.nparams
jver = Ref(0); CQ = CQRState(jver, nres, N); j1c! = counted_jac(j1!, jver); j2c! = counted_jac(j2!, jver)
Z = parse.(Float64, reduce(hcat, split.(readlines(joinpath(data, "starts_$(name).txt")))))
let z = Z[:, 1], Ja = j1!(zeros(nres, N), z), Jb = j2!(zeros(nres, N), z)
    println("blocked vs unblocked J: rel diff ", maximum(abs, Ja - Jb) / maximum(abs, Ja), "; groups ", G2[])
end
const NF = Ref(0); const NJ = Ref(0)
cnt(f) = (a, b, p = nothing) -> (NF[] += 1; f(a, b, p))
cntj(j) = (a, b, p = nothing) -> (NJ[] += 1; j(a, b, p))
arms = [("old", f0!, j0!, false, false), ("fast", f1!, j1!, false, false),
        ("fast+cqr", f1!, j1c!, true, false), ("fast+cqr+copy", f1!, j1c!, true, true),
        ("fast+cqr+copy+blk", f2!, j2c!, true, true)]
cpu() = ccall(:clock, Clong, ()) / 1e6
function go(arm, k, mi)
    nm, f, j, cqr, fc = arm
    FASTCOPY[] = fc
    alg = cqr ? LevenbergMarquardt(; linsolve = CachedQRLS(CQ)) : LevenbergMarquardt()
    prob = NonlinearLeastSquaresProblem(NonlinearFunction(cnt(f); jac = cntj(j), resid_prototype = zeros(nres)), copy(Z[:, k+1]))
    NF[] = 0; NJ[] = 0
    t0 = cpu()
    sol = try
        solve(prob, alg; maxiters = mi, abstol = 1e-15, reltol = 1e-15)
    catch e
        e isa LinearAlgebra.SingularException || rethrow(); nothing
    end
    dt = cpu() - t0
    FASTCOPY[] = false
    return sol === nothing ? (dt, 0, 0, 0) : (dt, sol.stats.nsteps, NF[], NJ[])
end
for a in arms
    go(a, 0, 3)
end
T = zeros(length(arms), 4)
for r in 1:rounds, k in 0:ns-1
    order = circshift(1:length(arms), r + k)
    for i in order
        dt, st, nf, nj = go(arms[i], k, M)
        T[i, :] .+= (dt, st, nf, nj)
    end
end
@printf("%s: %d starts x %d rounds, maxiters %d\n", name, ns, rounds, M)
@printf("%-18s %9s %8s %8s %8s %9s %8s\n", "arm", "cpu_s", "steps", "f/step", "j/step", "ms/step", "speedup")
for (i, a) in enumerate(arms)
    @printf("%-18s %9.2f %8d %8.3f %8.3f %9.3f %8.3f\n", a[1], T[i, 1], T[i, 2], T[i, 3] / T[i, 2], T[i, 4] / T[i, 2],
            1e3 * T[i, 1] / T[i, 2], (T[1, 1] / T[1, 2]) / (T[i, 1] / T[i, 2]))
end
