# Validate the Julia parametrization against structured2.py (export_design.py references) and time r+J.
# Usage: julia --project=ENV validate.jl DESIGN
using LinearAlgebra; BLAS.set_num_threads(1)
include(joinpath(@__DIR__, "structured_ns.jl"))
name = ARGS[1]; data = joinpath(@__DIR__, "data")
D = loaddesign(joinpath(data, "design_$(name).json"))
K = Kernel(joinpath(data, "table_s$(D.s)_p$(D.p).json"), D.s)
f!, j!, nres = make_fj(D, K)
refs = JSON.parsefile(joinpath(data, "ref_$(name).json"))
relerr(a, b) = maximum(abs, a .- b) / max(1.0, maximum(abs, b))
for (k, R) in enumerate(refs)
    z = Float64.(R["z"]); rj = Float64.(R["r_jax"]); Jj = reduce(hcat, [Float64.(v) for v in R["J_jax"]])'
    Jf = reduce(hcat, [Float64.(v) for v in R["J_fast"]])'
    @assert length(rj) == nres "residual length $(length(rj)) vs $nres"
    r = f!(zeros(nres), z); J = j!(zeros(nres, D.nparams), z)
    println("ref $k: residual rel err vs JAX $(round(relerr(r, rj), sigdigits=3)), Jacobian rel err vs JAX $(round(relerr(J, Jj), sigdigits=3)), vs Python fast $(round(relerr(J, Jf), sigdigits=3)); max|r| $(round(maximum(abs, rj), sigdigits=3)), max|J| $(round(maximum(abs, Jj), sigdigits=3))")
end
z = Float64.(refs[1]["z"]); r = zeros(nres); J = zeros(nres, D.nparams)
f!(r, z); j!(J, z)
n = 200
t_r = @elapsed for _ in 1:n; f!(r, z); end
t_j = @elapsed for _ in 1:n; j!(J, z); end
println("timing ($name): f! $(round(1000t_r/n, digits=3)) ms, j! $(round(1000t_j/n, digits=3)) ms, f!+j! $(round(1000(t_r+t_j)/n, digits=3)) ms")
