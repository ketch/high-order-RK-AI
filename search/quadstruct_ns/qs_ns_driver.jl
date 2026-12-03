# NonlinearSolve LevenbergMarquardt (geodesic acceleration on: ALG = geo; off: nogeo) in a quadstruct
# design (qs_eval.jl), on the starts written by export_design.py (the same starts qs_search.py draws
# with that seed).
# Usage: julia -t 1 --project=ENV qs_ns_driver.jl ALG DESIGN SEED k0 k1 outdir [maxiters=8000]
#   runs starts k0..k1-1 (0-based, as in qs_search.py). At startup it checks residual and Jacobian
#   against quadstruct.make_fast (data/ref_*) to 1e-12 relative and stops if they disagree.
# Log line (outdir/log_ns<ALG>_<DESIGN>_seed<SEED>_k<k0>-<k1>.txt), same columns as qs_search.py plus
# the return code:   k  max|order res|  max|D(1) res|  max|coef|  nsteps  seconds  retcode
# Success (as qs_search.py): max|order res| < 1e-10; the tableau x (A lower part, b) is saved.
using LinearAlgebra; BLAS.set_num_threads(1)
using NonlinearSolve
include(joinpath(@__DIR__, "qs_eval.jl"))

alg, name = ARGS[1], ARGS[2]; seed, k0, k1 = parse.(Int, ARGS[3:5]); outdir = ARGS[6]
maxiters = length(ARGS) >= 7 ? parse(Int, ARGS[7]) : 8000
# a file data/skip_<DESIGN> makes the driver exit at once (used to drop a design from a running rotation)
if isfile(joinpath(QSDATA, "skip_$(name)"))
    println("skipping $name: $(joinpath(QSDATA, "skip_$(name)")) exists"); exit(0)
end
mkpath(outdir)
D = loaddesign(name); f!, j!, nres, nt = make_rj(D)
Z = parse.(Float64, reduce(hcat, split.(readlines(joinpath(QSDATA, "starts_$(name)_seed$(seed).txt")))))
@assert size(Z, 1) == D.nparams && k1 <= size(Z, 2) "starts file has $(size(Z)) entries"
let R0 = parse.(Float64, readlines(joinpath(QSDATA, "ref_$(name)_seed$(seed)_r.txt"))),
    J0 = permutedims(parse.(Float64, reduce(hcat, split.(readlines(joinpath(QSDATA, "ref_$(name)_seed$(seed)_J.txt"))))))
    for k in 1:3
        r = f!(zeros(nres), Z[:, k]); J = j!(zeros(nres, D.nparams), Z[:, k])
        er = maximum(abs, r .- R0[(k-1)*nres+1:k*nres]) / maximum(abs, R0[(k-1)*nres+1:k*nres])
        eJ = maximum(abs, J .- J0[(k-1)*nres+1:k*nres, :]) / maximum(abs, J0[(k-1)*nres+1:k*nres, :])
        @assert er < 1e-12 && eJ < 1e-12 "mismatch with quadstruct.make_fast at start $k: $er $eJ"
    end
end
A = alg == "geo" ? LevenbergMarquardt() :
    alg == "nogeo" ? LevenbergMarquardt(; disable_geodesic = Val(true)) : error("unknown ALG $alg")
logf = open(joinpath(outdir, "log_ns$(alg)_$(name)_seed$(seed)_k$(k0)-$(k1).txt"), "a")
println(logf, "# ns$alg $name seed=$seed maxiters=$maxiters nparams=$(D.nparams) residuals=$nres"); flush(logf)
function runstart(k; record = true)
    prob = NonlinearLeastSquaresProblem(NonlinearFunction(f!; jac = j!, resid_prototype = zeros(nres)),
                                        copy(Z[:, k+1]))
    t0 = time()
    sol = solve(prob, A; maxiters = maxiters, abstol = 1e-15, reltol = 1e-15)
    dt = time() - t0
    r = f!(zeros(nres), sol.u); ro = maximum(abs, r[1:nt])
    rd = D.wD != 0 ? maximum(abs, r[nt+1:nt+D.s]) : NaN
    x = tox(D, sol.u)
    record || return
    println(logf, "$k $(round(ro, sigdigits=4)) $(round(rd, sigdigits=4)) $(round(maximum(abs, x), sigdigits=3)) ",
            "$(sol.stats.nsteps) $(round(dt, digits=2)) $(sol.retcode)")
    flush(logf)
    if ro < 1e-10
        open(joinpath(outdir, "sol_ns$(alg)_$(name)_seed$(seed)_$(k).txt"), "w") do io
            foreach(v -> println(io, repr(v)), x)
        end
    end
end
runstart(k0; record = false)          # compile
for k in k0:k1-1; runstart(k); end
close(logf)
