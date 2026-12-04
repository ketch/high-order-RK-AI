# Profile of the structured-search callbacks (performance agent, 2026-12-04).
# Usage: julia -t 1 --project=ENV profile_cb.jl DESIGN nstarts_component nstarts_solve maxiters
# Part 1: time of each component of f! and j! (make_fj with RevKernel2) at the first starts.
# Part 2: NonlinearSolve LM (geodesic) on starts 0..nstarts_solve-1 with timed callbacks: fraction of the
# solve spent in f!, j! and elsewhere (NonlinearSolve's own linear algebra and bookkeeping).
using LinearAlgebra; BLAS.set_num_threads(1)
using NonlinearSolve, ForwardDiff, Printf, Statistics
const SNS = joinpath(@__DIR__, "..", "structured_ns")
include(joinpath(SNS, "structured_ns.jl"))
include(joinpath(@__DIR__, "..", "..", "analysis", "eval_scaling", "trijac_slots.jl"))
name = ARGS[1]; nc, nsolve, maxiters = parse.(Int, ARGS[2:4])
data = get(ENV, "SNS_DATA", joinpath(@__DIR__, "data"))
D = loaddesign(joinpath(data, "design_$(name).json"))
K = Kernel(joinpath(data, "table_s$(D.s)_p$(D.p).json"), D.s)
RK = RevKernel2(K)
f!, j!, nres = make_fj(D, K; RK = RK)
Z = parse.(Float64, reduce(hcat, split.(readlines(joinpath(data, "starts_$(name).txt")))))
nx = D.s * (D.s - 1) ÷ 2 + D.s; N = D.nparams
println("design $name s=$(D.s) p=$(D.p) nparams=$N nres=$nres nt=$(K.nt) nx=$nx")

"""median time in microseconds of n calls (after one warm-up call), and bytes allocated per call"""
function tm(g, n)
    g()
    ts = Float64[]
    a = @allocated g()
    for _ in 1:n
        t = time_ns(); g(); push!(ts, (time_ns() - t) / 1e3)
    end
    return median(ts), a
end

sf = z -> small_fn(D, z)
cfg = ForwardDiff.JacobianConfig(sf, zeros(N), ForwardDiff.Chunk{min(N, 64)}())
Dzx = zeros(nx, N); Jo = zeros(K.nt, N)
r = zeros(nres); J = zeros(nres, N)
rows = Dict{String,Vector{Float64}}()
for k in 0:nc-1
    z = Z[:, k+1]; x = small_fn(D, z)[1:nx]
    Dz = ForwardDiff.jacobian(sf, z, cfg); copyto!(Dzx, view(Dz, 1:nx, :))
    res = [
        "small_fn" => tm(() -> small_fn(D, z), 200),
        "ForwardDiff Dz" => tm(() -> ForwardDiff.jacobian(sf, z, cfg), 50),
        "kernel_rev2! (r+JT)" => tm(() -> kernel_rev2!(RK, x), 50),
        "resonly!" => tm(() -> resonly!(K, x), 200),
        "mul! JT'*Dzx" => tm(() -> mul!(Jo, transpose(RK.JT), Dzx), 200),
        "f! total" => tm(() -> f!(r, z), 100),
        "j! total" => tm(() -> j!(J, z), 50),
        "J'J (syrk-like)" => tm(() -> J' * J, 200),
        "qr(J)" => tm(() -> qr(J), 50),
    ]
    for (nm, (t, a)) in res
        push!(get!(rows, nm, Float64[]), t)
        k == 0 && @printf("  %-22s allocates %10d bytes/call\n", nm, a)
    end
end
println("component medians over $nc starts (microseconds per call):")
for nm in ["small_fn", "ForwardDiff Dz", "kernel_rev2! (r+JT)", "resonly!", "mul! JT'*Dzx", "f! total", "j! total", "J'J (syrk-like)", "qr(J)"]
    @printf("  %-22s %10.1f  (min %8.1f max %8.1f)\n", nm, median(rows[nm]), minimum(rows[nm]), maximum(rows[nm]))
end

# ---- part 2: solve with timed callbacks
const TF = Ref(0.0); const TJ = Ref(0.0); const NF = Ref(0); const NJ = Ref(0)
ft!(r, z, p = nothing) = (t = time_ns(); f!(r, z); TF[] += (time_ns() - t) / 1e9; NF[] += 1; r)
jt!(J, z, p = nothing) = (t = time_ns(); j!(J, z); TJ[] += (time_ns() - t) / 1e9; NJ[] += 1; J)
A = LevenbergMarquardt()
function solve1(k, mi)
    prob = NonlinearLeastSquaresProblem(NonlinearFunction(ft!; jac = jt!, resid_prototype = zeros(nres)), copy(Z[:, k+1]))
    TF[] = 0; TJ[] = 0; NF[] = 0; NJ[] = 0
    st = @timed sol = try
        solve(prob, A; maxiters = mi, abstol = 1e-15, reltol = 1e-15)
    catch e
        e isa LinearAlgebra.SingularException || rethrow(); nothing
    end
    return sol, st
end
solve1(0, 5)
println("solves (maxiters $maxiters): k outcome time_s f_s nf j_s nj other_s gc_s steps")
tot = zeros(4)
for k in 0:nsolve-1
    sol, st = solve1(k, maxiters)
    if sol === nothing
        println("  $k singular"); continue
    end
    mx = maximum(abs, f!(zeros(nres), sol.u))
    other = st.time - TF[] - TJ[]
    tot .+= [st.time, TF[], TJ[], other]
    @printf("  %3d %-5s %8.3f %8.3f %6d %8.3f %6d %8.3f %6.3f %6d\n", k, mx < 1e-9 ? "ok" : "fail", st.time, TF[], NF[], TJ[], NJ[], other, st.gctime, sol.stats.nsteps)
end
@printf("fractions: f! %.3f  j! %.3f  other %.3f  (total %.2f s)\n", tot[2] / tot[1], tot[3] / tot[1], tot[4] / tot[1], tot[1])
