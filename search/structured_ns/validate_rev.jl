# Validate the reverse-mode r+J kernel (analysis/eval_scaling/trijac_slots.jl) against the forward
# kernel and the exported references for a design, and time f!/j! with both kernels.
# Usage: julia -t 1 --project=ENV validate_rev.jl DESIGN
using LinearAlgebra; BLAS.set_num_threads(1)
include(joinpath(@__DIR__, "structured_ns.jl"))
include(joinpath(@__DIR__, "..", "..", "analysis", "eval_scaling", "trijac_slots.jl"))
name = ARGS[1]; data = joinpath(@__DIR__, "data")
D = loaddesign(joinpath(data, "design_$(name).json"))
K = Kernel(joinpath(data, "table_s$(D.s)_p$(D.p).json"), D.s)
RK = RevKernel(K)
f!, j!, nres = make_fj(D, K)
fr!, jr!, _ = make_fj(D, K; RK = RK)
relerr(a, b) = maximum(abs, a .- b) / max(1.0, maximum(abs, b))
refs = JSON.parsefile(joinpath(data, "ref_$(name).json"))
for (k, R) in enumerate(refs)
    key = haskey(R, "r_jax") ? "jax" : "fast"
    z = Float64.(R["z"]); rr = Float64.(R["r_$key"]); Jr = reduce(hcat, [Float64.(v) for v in R["J_$key"]])'
    r1 = f!(zeros(nres), z); J1 = j!(zeros(nres, D.nparams), z)
    r2 = fr!(zeros(nres), z); J2 = jr!(zeros(nres, D.nparams), z)
    println("ref $k ($key): forward vs ref r $(round(relerr(r1, rr), sigdigits=3)) J $(round(relerr(J1, Jr), sigdigits=3)); ",
            "rev vs forward J $(round(relerr(J2, J1), sigdigits=3)); rev vs ref J $(round(relerr(J2, Jr), sigdigits=3)); max|J| $(round(maximum(abs, Jr), sigdigits=3))")
end
z = Float64.(refs[1]["z"]); r = zeros(nres); J = zeros(nres, D.nparams)
f!(r, z); j!(J, z); jr!(J, z)
n = 20
t_f = @elapsed for _ in 1:n; f!(r, z); end
t_j = @elapsed for _ in 1:n; j!(J, z); end
t_jr = @elapsed for _ in 1:n; jr!(J, z); end
println("timing ($name, nparams $(D.nparams), residuals $nres): f! $(round(1000t_f/n, digits=3)) ms; j! forward $(round(1000t_j/n, digits=2)) ms; j! rev $(round(1000t_jr/n, digits=2)) ms")
