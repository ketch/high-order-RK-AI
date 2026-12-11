# Search for explicit RK methods of LINEAR order p (caterpillar conditions, lincond.jl) on a schedule
# (stage 1 at step 0, widths w_1..w_(d-1)), from random or structured (GBS extrapolation) starts.
# Solver: NonlinearSolve LevenbergMarquardt (geodesic acceleration), the project default.
# Usage: julia -t1 --project=ENV lsearch.jl p widths startkind k0 k1 maxiters outdir [seed]
#   startkind: "nodes" (as psearch.jl), "gauss", or "gbs" (env GBS_NS = comma-separated even step numbers,
#   SIG_EXTRA (rows of the extra stages, default 0.1), SIG_PERT (absolute perturbation of all free unknowns,
#   default 0.01), JITTER (layout randomness, default 0.9)).
#   env DUMPDIR: write the start vectors (x layout of psearch.jl: strict lower A by rows, then b) and exit.
# Log line: k success max_res maxcoef nsteps seconds retcode [newton: 2-norms]
# Success: max |relative residual| < 1e-10 and max |coefficient| < 1e4. Then a float64 Gauss-Newton screen
# (minimum-norm SVD step, 4 iterations) is logged; quadratic decrease to ~1e-14 marks a likely regular solution.
using LinearAlgebra; BLAS.set_num_threads(1)
using NonlinearSolve, Random, Printf
include(joinpath(@__DIR__, "lincond.jl")); include(joinpath(@__DIR__, "gbs.jl"))

p = parse(Int, ARGS[1]); widths = parse.(Int, split(ARGS[2], ",")); startkind = ARGS[3]
k0, k1, maxiters = parse.(Int, ARGS[4:6]); outdir = ARGS[7]; seed = length(ARGS) >= 8 ? parse(Int, ARGS[8]) : 1
mkpath(outdir)
s, step, free = schedule_free(widths)
L = LinCond(p, s, free); nz = nunk(L); nt = ncond(L)
const GNS = parse.(Int, split(get(ENV, "GBS_NS", "2"), ","))
const SIGE = parse(Float64, get(ENV, "SIG_EXTRA", "0.1")); const SIGP = parse(Float64, get(ENV, "SIG_PERT", "0.01"))
const JIT = parse(Float64, get(ENV, "JITTER", "0.9"))
const ALG = get(ENV, "ALG", "ns")      # "ns" (NonlinearSolve LM), "mylm" or "hybrid" (see below)

function start(k)
    rng = MersenneTwister(hash((seed, k, startkind)))
    if startkind == "gauss"
        return 0.5 .* randn(rng, nz)
    elseif startkind == "nodes"
        c = vcat(0.0, rand(rng, s - 1)); A = zeros(s, s)
        for i in 2:s
            npred = count(j -> step[j] < step[i], 1:i-1)
            for j in 1:i-1
                step[j] < step[i] && (A[i, j] = c[i] / npred + 0.3 * randn(rng))
            end
        end
        return vcat([A[i, j] for (i, j) in free], 1 / s .+ 0.3 .* randn(rng, s))
    elseif startkind == "gbs"
        res = gbs_start(GNS, widths, rng; sig_extra = SIGE, jitter = JIT)
        res === nothing && error("GBS layout failed")
        A, b, st = res; @assert st == step
        z = vcat([A[i, j] for (i, j) in free], b)
        return z .+ SIGP .* randn(rng, nz)
    else
        error("unknown start kind $startkind")
    end
end

if haskey(ENV, "DUMPDIR")
    mkpath(ENV["DUMPDIR"])
    for k in k0:k1-1
        open(joinpath(ENV["DUMPDIR"], "start_k$(k).txt"), "w") do io
            foreach(v -> println(io, repr(v)), z_to_x(L, start(k)))
        end
    end
    exit()
end

Jbuf = zeros(nt, nz); rbuf = zeros(nt)
f!(r, z, _) = residual!(r, L, z)
function j!(J, z, _)
    resjac!(rbuf, J, L, z); J
end
function newton_screen(z; iters = 4, rtol = 1e-10)
    z = copy(z); r = zeros(nt); J = zeros(nt, nz); out = Float64[]
    resjac!(r, J, L, z); push!(out, norm(r))
    for it in 1:iters
        F = svd(J); rk = count(>(rtol * F.S[1]), F.S)
        dz = F.V[:, 1:rk] * ((F.U[:, 1:rk]' * r) ./ F.S[1:rk])
        lam = 1.0; z0 = copy(z); res = norm(r); ok = false
        for _ in 0:10
            z .= z0 .- lam .* dz; residual!(r, L, z)
            norm(r) < res && (ok = true; break)
            lam /= 2
        end
        ok || (z .= z0; break)
        resjac!(r, J, L, z); push!(out, norm(r))
        norm(r) < 1e-14 && break
    end
    out
end

tag = "p$(p)lin_w$(join(widths, ""))_$(ALG == "ns" ? "" : ALG * "_")$(startkind)" * (startkind == "gbs" ? "$(join(GNS, "-"))_e$(SIGE)_q$(SIGP)" : "") * "_seed$(seed)"
logf = open(joinpath(outdir, "log_$(tag)_k$(k0)-$(k1).txt"), "w")
println(logf, "# p=$p linear, widths=$widths s=$s nz=$nz nt=$nt start=$startkind GBS_NS=$GNS SIG_EXTRA=$SIGE SIG_PERT=$SIGP JITTER=$JIT seed=$seed maxiters=$maxiters")
flush(logf)
alg = LevenbergMarquardt()
# ALG=mylm (env): a plain Levenberg-Marquardt with Marquardt scaling on the normal equations (Cholesky), used because
# NonlinearSolve's LM made no progress at all from some order-12 starts (depth-13 control, 2026-12-11), although damped
# steps from the same points reduce the residual. Returns (z, nsteps, retcode).
function mylm(z, mi)
    r = zeros(nt); J = zeros(nt, nz); rt = zeros(nt)
    resjac!(r, J, L, z); f0 = norm(r); lam = 1e-3; stall = 0; it = 0
    for outer it in 1:mi
        G = J' * J; g = J' * r; D = max.(diag(G), 1e-12 * maximum(diag(G)))
        acc = false
        for _ in 1:30
            M = Symmetric(G + lam * Diagonal(D))
            C = cholesky(M; check = false)
            if !issuccess(C)
                lam *= 4; continue
            end
            dz = C \ g; zt = z .- dz
            residual!(rt, L, zt); ft = norm(rt)
            if isfinite(ft) && ft < f0
                stall = (f0 - ft) < 1e-6 * f0 ? stall + 1 : 0
                z = zt; f0 = ft; lam = max(lam / 3, 1e-15); acc = true; break
            end
            lam *= 4
        end
        acc || return z, it, "NoDecrease"
        stall >= 50 && return z, it, "Stalled"
        maximum(abs, rt) < 1e-14 && return z, it, "Converged"
        resjac!(r, J, L, z)
    end
    z, it, "MaxIters"
end
function run(k; record = true, mi = maxiters)
    z0 = start(k)
    prob = NonlinearLeastSquaresProblem(NonlinearFunction(f!; jac = j!, resid_prototype = zeros(nt)), z0)
    t0 = time()
    sol = try
        if ALG == "mylm"
            zz, ns_, rc = mylm(copy(z0), mi); (u = zz, stats = (nsteps = ns_,), retcode = rc)
        elseif ALG == "hybrid"          # 100 steps of mylm, then NonlinearSolve LM from there
            zz, ns_, rc = mylm(copy(z0), min(100, mi))
            prob2 = NonlinearLeastSquaresProblem(NonlinearFunction(f!; jac = j!, resid_prototype = zeros(nt)), zz)
            sl = solve(prob2, alg; maxiters = mi, abstol = 1e-15, reltol = 1e-15)
            (u = sl.u, stats = (nsteps = ns_ + sl.stats.nsteps,), retcode = sl.retcode)
        else
            solve(prob, alg; maxiters = mi, abstol = 1e-15, reltol = 1e-15)
        end
    catch e
        e isa LinearAlgebra.SingularException || e isa DomainError || rethrow()
        record && (println(logf, "$k 0 NaN NaN 0 $(round(time() - t0, digits = 2)) exception_$(typeof(e))"); flush(logf))
        return
    end
    dt = time() - t0
    r = residual!(zeros(nt), L, sol.u); ro = maximum(abs, r); mc = maximum(abs, sol.u)
    succ = Int(ro < 1e-10 && mc < 1e4)
    record || return
    line = "$k $succ $(round(ro, sigdigits = 3)) $(round(mc, sigdigits = 3)) $(sol.stats.nsteps) $(round(dt, digits = 2)) $(sol.retcode)"
    if succ == 1
        ns = newton_screen(sol.u)
        line *= " newton " * join([@sprintf("%.2e", v) for v in ns], ",")
        open(joinpath(outdir, "sol_$(tag)_k$(k).txt"), "w") do io
            foreach(v -> println(io, repr(v)), z_to_x(L, sol.u))
        end
    elseif ro < 1e-6
        open(joinpath(outdir, "near_$(tag)_k$(k).txt"), "w") do io
            foreach(v -> println(io, repr(v)), z_to_x(L, sol.u))
        end
    end
    println(logf, line); flush(logf)
end
run(k0; record = false, mi = 3)      # compile
for k in k0:k1-1
    run(k)
end
println(logf, "# done"); close(logf)
