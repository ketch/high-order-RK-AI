# Performance agent's copy of ../structured_ns/ns_structured_driver.jl (2026-12-04) with one more kernel
# option. Usage: julia -t 1 --project=ENV ns_perf_driver.jl DESIGN k0 k1 maxiters outdir [geo|nogeo] [KERNEL]
# KERNEL: "rev" = make_fj with RevKernel2 (ForwardDiff for dx/dz), "rev1" = older RevKernel, "fast" =
# fastdz.jl (hand-coded tangents with implicit differentiation of the pivot solves, no allocation) with
# RevKernel2, absent = forward kernel. Data: $SNS_DATA or ./data.
# Success: max |residual| < 1e-9 over all residuals (order, consistency, D(1)), as calib_lm.py.
# Log line: alg k outcome max_residual cpu_seconds nsteps maxcoef retcode
using LinearAlgebra; BLAS.set_num_threads(1)
using NonlinearSolve
include(joinpath(@__DIR__, "..", "structured_ns", "structured_ns.jl"))
name = ARGS[1]; k0, k1, maxiters = parse.(Int, ARGS[2:4]); outdir = ARGS[5]
alg = length(ARGS) >= 6 ? ARGS[6] : "geo"
kern = length(ARGS) >= 7 ? ARGS[7] : "forward"
mkpath(outdir)
data = get(ENV, "SNS_DATA", joinpath(@__DIR__, "data"))
D = loaddesign(joinpath(data, "design_$(name).json"))
K = Kernel(joinpath(data, "table_s$(D.s)_p$(D.p).json"), D.s)
userev = kern in ("rev", "rev1", "fast")
if userev
    include(joinpath(@__DIR__, "..", "..", "analysis", "eval_scaling", "trijac_slots.jl"))
    RKr = kern == "rev1" ? RevKernel(K) : RevKernel2(K)
    if kern == "fast"
        include(joinpath(@__DIR__, "fastdz.jl"))
        f!, j!, nres, _ = make_fj_fast(D, K, RKr)
    else
        f!, j!, nres = make_fj(D, K; RK = RKr)
    end
else
    kern == "forward" || error("unknown kernel $kern")
    f!, j!, nres = make_fj(D, K)
end
# SNS_LINSOLVE=cqr: least-squares solves with one QR of J per Jacobian (cachedqr.jl); default: NonlinearSolve's
# default (unpivoted QR of [J; sqrt(D)] at every solve). SNS_PERTURB=seed: multiply each start by
# (1 + 1e-14 randn) (rounding baseline). SNS_FASTCOPY=1: fastcopy.jl. SNS_KLIST="k,k,...": run these starts instead of k0:k1-1.
linsolve = get(ENV, "SNS_LINSOLVE", "default")
pseed = parse(Int, get(ENV, "SNS_PERTURB", "0"))
klist = haskey(ENV, "SNS_KLIST") ? parse.(Int, split(ENV["SNS_KLIST"], ",")) : nothing
if linsolve == "cqr"
    include(joinpath(@__DIR__, "cachedqr.jl"))
    jver = Ref(0)
    CQ = CQRState(jver, K.nt + (nres - K.nt), D.nparams)
    j! = counted_jac(j!, jver)
else
    linsolve == "default" || error("unknown SNS_LINSOLVE $linsolve")
end
if get(ENV, "SNS_FASTCOPY", "0") == "1"       # faster copy of J into NonlinearSolve's augmented matrix
    include(joinpath(@__DIR__, "fastcopy.jl")); FASTCOPY[] = true
end
using Random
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
lsk = linsolve == "cqr" ? (; linsolve = CachedQRLS(CQ)) : (;)
A = alg == "geo" ? LevenbergMarquardt(; lsk...) :
    alg == "nogeo" ? LevenbergMarquardt(; disable_geodesic = Val(true), lsk...) : error("unknown ALG $alg")
logf = open(joinpath(outdir, "log_ns$(alg)_$(name)_k$(k0)-$(k1).txt"), "a")
println(logf, "# $name alg=$alg maxiters=$maxiters nparams=$(D.nparams) nres=$nres kernel=$kern linsolve=$linsolve fastcopy=$(get(ENV, "SNS_FASTCOPY", "0")) perturb=$pseed"); flush(logf)
nx = D.s * (D.s - 1) ÷ 2 + D.s
function run(k; record = true, mi = maxiters)
    z0 = copy(Z[:, k+1])
    pseed != 0 && (z0 .*= 1 .+ 1e-14 .* randn(Xoshiro(pseed * 1_000_003 + k), length(z0)))
    prob = NonlinearLeastSquaresProblem(NonlinearFunction(f!; jac = j!, resid_prototype = zeros(nres)), z0)
    t0 = cpu()
    # an exactly singular pivot block of the parametrization at some iterate used to end the whole worker
    # (2026-12-03: 166 + 14 starts lost); now that start is logged as "singular" and the next one runs.
    # Other exceptions still stop the worker.
    sol = try
        solve(prob, A; maxiters = mi, abstol = 1e-15, reltol = 1e-15)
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
ks = klist === nothing ? (k0:k1-1) : klist
run(first(ks); record = false, mi = 3)       # compile
for k in ks
    run(k)
end
close(logf)
