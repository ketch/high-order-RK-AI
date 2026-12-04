# Validate fastdz.jl against structured_ns.jl (ForwardDiff) and time both callbacks.
# Usage: julia -t 1 --project=ENV validate_fast.jl DESIGN nstarts
using LinearAlgebra; BLAS.set_num_threads(1)
using ForwardDiff, Printf, Statistics, JSON
include(joinpath(@__DIR__, "..", "structured_ns", "structured_ns.jl"))
include(joinpath(@__DIR__, "..", "..", "analysis", "eval_scaling", "trijac_slots.jl"))
include(joinpath(@__DIR__, "fastdz.jl"))
name = ARGS[1]; ns = parse(Int, ARGS[2])
data = get(ENV, "SNS_DATA", joinpath(@__DIR__, "data"))
D = loaddesign(joinpath(data, "design_$(name).json"))
K = Kernel(joinpath(data, "table_s$(D.s)_p$(D.p).json"), D.s)
RK = RevKernel2(K)
f0!, j0!, nres = make_fj(D, K; RK = RK)
f1!, j1!, nres1, W = make_fj_fast(D, K, RK)
@assert nres == nres1
N = D.nparams
Z = parse.(Float64, reduce(hcat, split.(readlines(joinpath(data, "starts_$(name).txt")))))
Rs = JSON.parsefile(joinpath(data, "ref_$(name).json"))
pts = vcat([Float64.(R["z"]) for R in Rs], [Z[:, k+1] for k in 0:ns-1])
sf = z -> small_fn(D, z)
cfg = ForwardDiff.JacobianConfig(sf, zeros(N), ForwardDiff.Chunk{min(N, 64)}())
rel(a, b) = maximum(abs, a .- b) / max(1, maximum(abs, b))
println("point  v_err  Dz_err  r_err  J_err  max|Dz|  max|J|")
worst = 0.0
for (k, z) in enumerate(pts)
    v0 = small_fn(D, z); Dz0 = ForwardDiff.jacobian(sf, z, cfg)
    smallfn!(W, D, z)
    ev = rel(W.v, v0); eD = rel(transpose(W.DT), Dz0)
    r0 = f0!(zeros(nres), z); r1 = f1!(zeros(nres), z)
    J0 = j0!(zeros(nres, N), z); J1 = j1!(zeros(nres, N), z)
    er = rel(r1, r0); eJ = rel(J1, J0)
    global worst = max(worst, eD, eJ, ev, er)
    @printf("%3d %9.2e %9.2e %9.2e %9.2e %9.2e %9.2e\n", k, ev, eD, er, eJ, maximum(abs, Dz0), maximum(abs, J0))
end
println("worst relative difference: $worst")

function tm(g, n)
    g(); ts = Float64[]; a = @allocated g()
    for _ in 1:n
        t = time_ns(); g(); push!(ts, (time_ns() - t) / 1e3)
    end
    return median(ts), a
end
r = zeros(nres); J = zeros(nres, N)
T = Dict{String,Vector{Float64}}()
for k in 0:ns-1
    z = Z[:, k+1]
    for (nm, g, n) in [("ForwardDiff Dz", () -> ForwardDiff.jacobian(sf, z, cfg), 50),
                       ("smallfn! deriv", () -> smallfn!(W, D, z), 200),
                       ("small_fn", () -> small_fn(D, z), 200),
                       ("smallfn! value", () -> smallfn!(W, D, z; deriv = false), 500),
                       ("f! old", () -> f0!(r, z), 200), ("f! fast", () -> f1!(r, z), 200),
                       ("j! old", () -> j0!(J, z), 50), ("j! fast", () -> j1!(J, z), 50)]
        t, a = tm(g, n)
        push!(get!(T, nm, Float64[]), t)
        k == 0 && @printf("  %-16s allocates %9d bytes/call\n", nm, a)
    end
end
println("medians over $ns starts (microseconds per call):")
for nm in ["ForwardDiff Dz", "smallfn! deriv", "small_fn", "smallfn! value", "f! old", "f! fast", "j! old", "j! fast"]
    @printf("  %-16s %10.1f\n", nm, median(T[nm]))
end
