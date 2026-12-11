# psearch_w.jl: psearch.jl (realization/parallel/) with weighted right-hand sides for the PREFIX problem of
# PREFIX_LEMMA.md: with WEIGHT_A=a (env), the condition for tree t with r vertices is
#   gamma(t) (r+a)!/r! beta.Phi(t) - 1 = 0,  i.e.  beta.Phi(t) = <omega_a Q_t>, omega_a = (1-t)^a/a!,
# where beta (stored in place of b) plays the role of b A^a of a method of order q+a whose levels 0..q-1 are the
# stages here. WEIGHT_A=0 gives psearch.jl. Tables: tablew_s{s}_p{q}[_lin].json from make_tables_w.py (with orders).
# Everything else (arguments, starts, logs, solution files) as in psearch.jl; the tag gets "_a{a}".
# Search for explicit RK methods of classical order p whose stages fit a given schedule ("profile"):
# stage 1 is alone on step 0, and step k = 1..p-1 holds w_k stages; a_ij may be nonzero only if
# step(j) < step(i). Every method found has depth <= p and runs in p steps on max(w) processors.
# Unknowns z = the free entries of A (row by row) and all of b. Residuals: weighted order conditions
# gamma(t) b.Phi(t) - 1 of all rooted trees with <= p vertices (rkfast instruction table + the triangular
# kernel search/reduced_ns/trijac_kernel.jl, Zhang's approach), plus optional bound rows
# max(0, |x| - BOUND) (BOUND = 0: none).
# Solver: NonlinearSolve LevenbergMarquardt (geodesic acceleration unless ALG = nogeo).
# Usage: julia -t1 --project=ENV psearch.jl p widths k0 k1 maxiters outdir [ALG] [BOUND] [STARTKIND] [SEED]
#   widths: comma-separated w_1..w_{p-1}; starts k0..k1-1, start k uses rng seed (SEED, k).
#   STARTKIND: "gauss" (a_ij, b_i ~ N(0, 0.5^2)) or "nodes" (c ~ U(0,1) sorted by step, row of A spread
#   evenly: a_ij = c_i/n_i + N(0, 0.3^2), b ~ 1/s + N(0, 0.3^2)).
# Log line: k success max_res maxcoef nsteps seconds retcode. Success: max |weighted residual| < 1e-10
# and max coefficient < 1e4. Solutions: x (strict lower A row by row, then b), one number per line.
using LinearAlgebra; BLAS.set_num_threads(1)
using NonlinearSolve, JSON, Random
const KERNEL = get(ENV, "TRIJAC", joinpath(@__DIR__, "..", "..", "search", "reduced_ns", "trijac_kernel.jl"))
include(KERNEL)
const TABDIR = get(ENV, "TABDIR", joinpath(@__DIR__, "tables"))
# TABSUFFIX="_lin": tables of the caterpillar trees only (order conditions for y' = M(t)y), from make_tables.py
const TABSUFFIX = get(ENV, "TABSUFFIX", "")

p = parse(Int, ARGS[1]); widths = parse.(Int, split(ARGS[2], ","))
# ANYDEPTH=1 (env) allows a schedule with another number of steps (e.g. widths 1,...,1 of length s-1: a full
# lower-triangular A, for calibration against sequential searches)
@assert (length(widths) == p - 1 || get(ENV, "ANYDEPTH", "0") == "1") && all(>=(1), widths)
k0, k1, maxiters = parse.(Int, ARGS[3:5]); outdir = ARGS[6]; mkpath(outdir)
alg = length(ARGS) >= 7 ? ARGS[7] : "geo"
BOUND = length(ARGS) >= 8 ? parse(Float64, ARGS[8]) : 0.0
startkind = length(ARGS) >= 9 ? ARGS[9] : "gauss"
seed = length(ARGS) >= 10 ? parse(Int, ARGS[10]) : 1
s = 1 + sum(widths)
step = vcat(0, reduce(vcat, [fill(k, w) for (k, w) in enumerate(widths)]))
m = s * (s - 1) ÷ 2
free = Int[]; q = 0
for i in 1:s, j in 1:i-1
    global q += 1
    step[j] < step[i] && push!(free, q)
end
append!(free, m+1:m+s)
nz = length(free)

d = JSON.parsefile(joinpath(TABDIR, "tablew_s$(s)_p$(p)$(TABSUFFIX).json"))
const WA = parse(Int, get(ENV, "WEIGHT_A", "0"))
levels = [Tuple(Vector{Int}(v) .+ 1 for v in L) for L in d["levels"]]
sel = Vector{Int}(d["selected"]) .+ 1; w = Float64.(d["gamma"]); ntab = d["n"]; nt = length(sel)
kind = Int[]; out = Int[]; lft = Int[]; rgt = Int[]
for (eo, ei, so, sl, sr) in levels
    append!(kind, zeros(Int, length(eo))); append!(out, eo); append!(lft, ei); append!(rgt, ones(Int, length(eo)))
    append!(kind, ones(Int, length(so))); append!(out, so); append!(lft, sl); append!(rgt, sr)
end
P = zeros(s, ntab); dP = zeros(m, s, ntab); rbuf = zeros(nt); Jx = zeros(nt, m + s)
rord = Vector{Int}(d["order"]); @assert length(rord) == nt
c0 = ones(nt); w .= w .* [Float64(factorial(big(r + WA)) / factorial(big(r))) for r in rord]  # residual relative to the target
xbuf = zeros(m + s)
nres = nt + (BOUND > 0 ? nz : 0)
function tox!(x, z)
    fill!(x, 0.0); x[free] .= z; x
end
# residual only (same instruction table, no derivatives): f! is called more often than j! by LM
# (all arrays are passed as arguments: a function barrier, since the script's globals are not typed)
Abuf = zeros(s, s)
function resonly!(r, x, s, m, Abuf, P, kind, out, lft, rgt, sel, w, c0)
    q = 0
    @inbounds for i in 1:s, j in 1:i-1
        q += 1; Abuf[i, j] = x[q]
    end
    @inbounds for i in 1:s
        P[i, 1] = 1.0
    end
    @inbounds for idx in eachindex(kind)
        k = out[idx]; p_ = lft[idx]
        if kind[idx] == 0
            for i in 1:s
                acc = 0.0
                for j in 1:i-1
                    acc += Abuf[i, j] * P[j, p_]
                end
                P[i, k] = acc
            end
        else
            rr = rgt[idx]
            for i in 1:s
                P[i, k] = P[i, p_] * P[i, rr]
            end
        end
    end
    @inbounds for t in eachindex(sel)
        k = sel[t]; acc = 0.0
        for i in 1:s
            acc += x[m+i] * P[i, k]
        end
        r[t] = w[t] * acc - c0[t]
    end
    r
end
function f!(r, z, _)
    tox!(xbuf, z)
    resonly!(rbuf, xbuf, s, m, Abuf, P, kind, out, lft, rgt, sel, w, c0)
    r[1:nt] .= rbuf
    BOUND > 0 && (r[nt+1:end] .= max.(0.0, abs.(z) .- BOUND))
    r
end
function j!(J, z, _)
    tox!(xbuf, z)
    resjac!(rbuf, Jx, P, dP, xbuf, s, kind, out, lft, rgt, sel, w, c0)
    J[1:nt, :] .= view(Jx, :, free)
    if BOUND > 0
        J[nt+1:end, :] .= 0.0
        for i in 1:nz
            abs(z[i]) > BOUND && (J[nt+i, i] = sign(z[i]))
        end
    end
    J
end
# self-check of the Jacobian against central differences at a random point
let z = 0.5 .* randn(MersenneTwister(99), nz), J = j!(zeros(nres, nz), z, nothing), h = 1e-6, err = 0.0
    for i in 1:nz
        zp = copy(z); zp[i] += h; zm = copy(z); zm[i] -= h
        fd = (f!(zeros(nres), zp, nothing) .- f!(zeros(nres), zm, nothing)) ./ (2h)
        err = max(err, maximum(abs, fd .- J[:, i]) / (1 + maximum(abs, J)))
    end
    # a wrong Jacobian gives O(1) differences; finite-difference error at p = 9 reaches ~3e-6 per column
    @assert err < 1e-5 "Jacobian check failed: $err"
    r1 = f!(zeros(nres), z, nothing); tox!(xbuf, z); resjac!(rbuf, Jx, P, dP, xbuf, s, kind, out, lft, rgt, sel, w, c0)
    @assert maximum(abs, r1[1:nt] .- rbuf) <= 1e-12 * (1 + maximum(abs, rbuf)) "resonly! disagrees with resjac!"
    println("Jacobian check: max rel. difference $err; s = $s, nz = $nz, conditions = $nt")
end
function start(k)
    rng = MersenneTwister(hash((seed, k)))
    if startkind == "gauss"
        return 0.5 .* randn(rng, nz)
    elseif startkind == "nodes"
        c = zeros(s)
        for i in 2:s
            c[i] = rand(rng)
        end
        x = zeros(m + s); q = 0
        for i in 1:s
            npred = count(j -> step[j] < step[i], 1:i-1)
            for j in 1:i-1
                q += 1
                step[j] < step[i] && (x[q] = c[i] / npred + 0.3 * randn(rng))
            end
        end
        x[m+1:m+s] .= 1 / s .+ 0.3 .* randn(rng, s)
        return x[free]
    elseif startswith(startkind, "files=")
        # start k = the (k+1)-th file listed in the list file (full x vectors, e.g. saved near misses)
        path = readlines(startkind[7:end])[k+1]
        # entries outside the schedule mask are dropped (set to zero): this projects e.g. a sequential solution
        # with the same number of stages onto the schedule
        x = parse.(Float64, readlines(path)); @assert length(x) == m + s
        return x[free]
    else
        error("unknown start kind $startkind")
    end
end
A = alg == "geo" ? LevenbergMarquardt() :
    alg == "nogeo" ? LevenbergMarquardt(; disable_geodesic = Val(true)) : error("unknown ALG $alg")
skname = startswith(startkind, "files=") ? "files" * string(hash(startkind) % 10000) : startkind
tag = "p$(p)$(TABSUFFIX)_a$(WA)_w$(join(widths, ""))_$(alg)_$(skname)_b$(Int(BOUND))_seed$(seed)"
# NEARSAVE (env): also save the end points of unsuccessful starts with max residual below this value
const NEARSAVE = parse(Float64, get(ENV, "NEARSAVE", "0"))
logf = open(joinpath(outdir, "log_$(tag)_k$(k0)-$(k1).txt"), "w")
println(logf, "# weight a=$WA p=$p$(TABSUFFIX) widths=$(widths) s=$s nz=$nz nt=$nt alg=$alg bound=$BOUND start=$startkind seed=$seed maxiters=$maxiters")
flush(logf)
function run(k; record = true)
    prob = NonlinearLeastSquaresProblem(NonlinearFunction(f!; jac = j!, resid_prototype = zeros(nres)), start(k))
    t0 = time()
    sol = try
        solve(prob, A; maxiters = maxiters, abstol = 1e-15, reltol = 1e-15)
    catch e
        e isa LinearAlgebra.SingularException || e isa DomainError || rethrow()
        record && (println(logf, "$k 0 NaN NaN 0 $(round(time() - t0, digits = 2)) exception_$(typeof(e))"); flush(logf))
        return
    end
    dt = time() - t0
    r = f!(zeros(nres), sol.u, nothing); ro = maximum(abs, r[1:nt]); mc = maximum(abs, sol.u)
    succ = Int(ro < 1e-10 && mc < 1e4)
    record || return
    println(logf, "$k $succ $(round(ro, sigdigits = 3)) $(round(mc, sigdigits = 3)) $(sol.stats.nsteps) $(round(dt, digits = 2)) $(sol.retcode)")
    flush(logf)
    if succ == 0 && ro < NEARSAVE
        open(joinpath(outdir, "near_$(tag)_k$(k).txt"), "w") do io
            foreach(v -> println(io, repr(v)), tox!(zeros(m + s), sol.u))
        end
    end
    if succ == 1
        open(joinpath(outdir, "sol_$(tag)_k$(k).txt"), "w") do io
            foreach(v -> println(io, repr(v)), tox!(zeros(m + s), sol.u))
        end
    end
end
run(k0; record = false)
for k in k0:k1-1
    run(k)
end
println(logf, "# done"); close(logf)
