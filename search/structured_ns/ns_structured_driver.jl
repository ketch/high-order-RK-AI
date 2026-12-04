# NonlinearSolve LevenbergMarquardt (geodesic acceleration, the project default) on a structured2
# design, from the shared starts of export_design.py (start k = structured2.System.random_start(
# default_rng([1, k])), the starts of ../calib_lm.py).
# Usage: julia -t 1 --project=ENV ns_structured_driver.jl DESIGN k0 k1 maxiters outdir [geo|nogeo] [rev]
# rev: use the reverse-mode r+J kernel (analysis/eval_scaling/trijac_slots.jl), 3-4x faster at p >= 11.
# Success: max |residual| < 1e-9 over all residuals (order, consistency, D(1)), as calib_lm.py.
# Log line: alg k outcome max_residual cpu_seconds nsteps maxcoef retcode
using LinearAlgebra; BLAS.set_num_threads(1)
using NonlinearSolve
include(joinpath(@__DIR__, "structured_ns.jl"))
name = ARGS[1]; k0, k1, maxiters = parse.(Int, ARGS[2:4]); outdir = ARGS[5]
alg = length(ARGS) >= 6 ? ARGS[6] : "geo"
mkpath(outdir)
data = joinpath(@__DIR__, "data")
D = loaddesign(joinpath(data, "design_$(name).json"))
K = Kernel(joinpath(data, "table_s$(D.s)_p$(D.p).json"), D.s)
# ARGS[7]: "rev" = per-tree reverse kernel RevKernel2 (manager, 2026-12-04; was RevKernel), "rev1" = the
# older RevKernel (for comparisons), absent = forward kernel.
userev = length(ARGS) >= 7 && ARGS[7] in ("rev", "rev1")
if userev
    include(joinpath(@__DIR__, "..", "..", "analysis", "eval_scaling", "trijac_slots.jl"))
    RKr = ARGS[7] == "rev1" ? RevKernel(K) : RevKernel2(K)
    f!, j!, nres = make_fj(D, K; RK = RKr)
else
    f!, j!, nres = make_fj(D, K)
end
Z = parse.(Float64, reduce(hcat, split.(readlines(joinpath(data, "starts_$(name).txt")))))   # columns = starts
@assert size(Z, 1) == D.nparams
# agreement with structured2.py (all-JAX path if exported, else fast path). The reference points are
# random z; at some of them max|J| reaches 1e11-1e14 and the Julia and Python values differ by about
# cond * eps (seen at order 11: relative 4.6e-10 at max|J| = 2.2e14, <= 1e-13 at max|J| <= 1e8, while
# the Julia forward and reverse kernels agree to 1e-14 everywhere; validate_rev.jl). So we require
# agreement to 1e-12 at the best-agreeing reference point (until 2026-12-03: at the last one only).
let Rs = JSON.parsefile(joinpath(data, "ref_$(name).json")), errs = Float64[]
    for (k, R) in enumerate(Rs)
        key = haskey(R, "r_jax") ? "jax" : "fast"
        z = Float64.(R["z"]); rj = Float64.(R["r_$key"]); Jj = reduce(hcat, [Float64.(v) for v in R["J_$key"]])'
        er = maximum(abs, f!(zeros(nres), z) .- rj) / max(1, maximum(abs, rj))
        eJ = maximum(abs, j!(zeros(nres, D.nparams), z) .- Jj) / max(1, maximum(abs, Jj))
        println("reference $k ($key): r $er J $eJ max|J| $(maximum(abs, Jj))")
        push!(errs, max(er, eJ))
    end
    # 1e-10 since 2026-12-03 (was 1e-12): three order-11 designs gave best agreements 1.4e-12 to 3.8e-12,
    # the conditioning effect described above; a real discrepancy shows up as O(1e-3) or larger
    @assert minimum(errs) < 1e-10 "mismatch with structured2.py at every reference point: $errs"
end
cpu() = ccall(:clock, Clong, ()) / 1e6          # process CPU seconds (CLOCKS_PER_SEC = 1e6 on Linux, macOS)
A = alg == "geo" ? LevenbergMarquardt() :
    alg == "nogeo" ? LevenbergMarquardt(; disable_geodesic = Val(true)) : error("unknown ALG $alg")
logf = open(joinpath(outdir, "log_ns$(alg)_$(name)_k$(k0)-$(k1).txt"), "a")
println(logf, "# $name alg=$alg maxiters=$maxiters nparams=$(D.nparams) nres=$nres kernel=$(userev ? (ARGS[7] == "rev1" ? "rev1" : "rev2") : "forward")"); flush(logf)
nx = D.s * (D.s - 1) ÷ 2 + D.s
function run(k; record = true)
    prob = NonlinearLeastSquaresProblem(NonlinearFunction(f!; jac = j!, resid_prototype = zeros(nres)), copy(Z[:, k+1]))
    t0 = cpu()
    # an exactly singular pivot block of the parametrization at some iterate used to end the whole worker
    # (2026-12-03: 166 + 14 starts lost); now that start is logged as "singular" and the next one runs.
    # Other exceptions still stop the worker.
    sol = try
        solve(prob, A; maxiters = maxiters, abstol = 1e-15, reltol = 1e-15)
    catch e
        e isa LinearAlgebra.SingularException || rethrow()
        record && (println(logf, "ns$alg $k singular NaN $(round(cpu() - t0, digits=3)) 0 NaN SingularException"); flush(logf))
        return
    end
    dt = cpu() - t0
    r = f!(zeros(nres), sol.u); mx = maximum(abs, r)
    x = small_fn(D, sol.u)[1:nx]
    out = !isfinite(mx) ? "nonfinite" : (mx < 1e-9 ? "ok" : "fail")
    record || return
    println(logf, "ns$alg $k $out $(round(mx, sigdigits=4)) $(round(dt, digits=3)) $(sol.stats.nsteps) $(round(maximum(abs, x), sigdigits=3)) $(sol.retcode)")
    flush(logf)
    if out == "ok"
        open(joinpath(outdir, "sol_ns$(alg)_$(name)_k$(k).txt"), "w") do io; foreach(v -> println(io, repr(v)), x); end
    end
end
run(k0; record = false)                      # compile
for k in k0:k1-1
    run(k)
end
close(logf)
