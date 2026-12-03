# NonlinearSolve LM (geodesic ON/OFF) in the reduced (Khashin) parametrization of search/reduced.py:
# b_2 = 0, C(2) at stages >= 3, Khashin's level-3 formula for a_k3, c_2 = 1 fixed; residuals
# [order conditions of x(z) (weighted); D(1); max(0, |x| - 50)], as in reduced.make_reduced_residual
# (mu = wD = 1, bound = 50). Jacobian: triangular kernel J_x(x(z)) * dx/dz (ForwardDiff) for the order
# rows, ForwardDiff for the D(1) and bound rows.
# WORKER version of ns_reduced_driver.jl: reads start indices (0-based) from stdin, one per line, and after
# each start writes "done k" to stdout (so a controller can alternate it with another solver on one CPU).
# A line "quit" ends it. Per-start process CPU time is measured with clock() (single-threaded process).
# Usage: julia -t 1 --project=<env> ns_reduced_worker.jl ALG s p outdir tag   (ALG = geo | nogeo)
# Success (as reduced_search.py): max|order res| < 1e-10 and max|D(1)| < 1e-10. Log line:
#   rALG s p k success max_order_res max_D1 maxcoef nsteps seconds retcode
using LinearAlgebra; BLAS.set_num_threads(1)
using NonlinearSolve, ForwardDiff
include(joinpath(@__DIR__, "..", "rkeval.jl")); include(joinpath(@__DIR__, "..", "trijac_kernel.jl"))
cputime() = ccall(:clock, Clong, ()) / 1_000_000   # CLOCKS_PER_SEC = 1e6 on Linux and macOS
alg = ARGS[1]; s, p = parse.(Int, ARGS[2:3]); outdir = ARGS[4]; tag = ARGS[5]; mkpath(outdir)
const BOUND = 50.0; const C2 = 1.0
aidx = [(k, j) for k in 5:s for j in 4:k-1]; nc = s - 2; nb = s - 1; nz = nc + length(aidx) + nb
pos = Dict(kj => i for (i, kj) in enumerate(aidx))
function build(z::AbstractVector{E}) where {E}
    c = vcat(zero(E), E(C2), z[1:nc])
    af = z[nc+1:nc+length(aidx)]; bf = z[nc+length(aidx)+1:end]
    b = vcat(bf[1:1], zero(E), bf[2:end])
    A = zeros(E, s, s); A[2, 1] = C2; c3 = c[3]
    for k in 3:s
        row = zeros(E, s)
        for j in 4:k-1; row[j] = af[pos[(k, j)]]; end
        ck = c[k]
        if k >= 4
            ssum = sum((row[i] * c[i] * (3c[i] - 2c3) for i in 4:k-1); init = zero(E))
            row[3] = (ck^2 * (ck - c3) - ssum) / c3^2
        end
        s2 = sum((row[j] * c[j] for j in 3:k-1); init = zero(E))
        row[2] = (ck^2 / 2 - s2) / C2
        row[1] = ck - sum(row[2:end])
        A[k, :] = row
    end
    return A, b
end
function tox(z::AbstractVector{E}) where {E}
    A, b = build(z); x = E[]
    for i in 1:s, j in 1:i-1; push!(x, A[i, j]); end
    vcat(x, b)
end
function extra(z::AbstractVector{E}) where {E}
    A, b = build(z); c = A * ones(E, s); x = tox(z)
    vcat(vec(b' * A) .- b .* (1 .- c), max.(zero(E), abs.(x) .- BOUND))
end
T = loadtab(s, p); nt = length(T.sel); m = s * (s - 1) ÷ 2
kind = Int[]; out = Int[]; lft = Int[]; rgt = Int[]
for (eo, ei, so, sl, sr) in T.levels
    append!(kind, zeros(Int, length(eo))); append!(out, eo); append!(lft, ei); append!(rgt, ones(Int, length(eo)))
    append!(kind, ones(Int, length(so))); append!(out, so); append!(lft, sl); append!(rgt, sr)
end
P = zeros(s, T.n); dP = zeros(m, s, T.n); rbuf = zeros(nt); c0 = ones(nt); Jx = zeros(nt, m + s)
nres = nt + s + m + s
function f!(r, z, _)
    x = tox(z)
    resjac!(rbuf, Jx, P, dP, x, s, kind, out, lft, rgt, T.sel, T.w, c0)
    r[1:nt] .= rbuf; r[nt+1:end] .= extra(z); r
end
function j!(J, z, _)
    x = tox(z)
    resjac!(rbuf, Jx, P, dP, x, s, kind, out, lft, rgt, T.sel, T.w, c0)
    J[1:nt, :] .= Jx * ForwardDiff.jacobian(tox, z)
    J[nt+1:end, :] .= ForwardDiff.jacobian(extra, z); J
end
Z = parse.(Float64, reduce(hcat, split.(readlines(joinpath(DATA, "rstarts_s$(s)_p$(p).txt")))))
# check against the JAX implementation in reduced.py at the first start
let r0 = parse.(Float64, readlines(joinpath(DATA, "rres0_s$(s)_p$(p).txt"))), r = f!(zeros(nres), Z[:, 1], nothing)
    J0 = parse.(Float64, reduce(hcat, split.(readlines(joinpath(DATA, "rjac0_s$(s)_p$(p).txt")))))'
    J = j!(zeros(nres, nz), Z[:, 1], nothing)
    er = maximum(abs, r .- r0) / (1 + maximum(abs, r0)); eJ = maximum(abs, J .- J0) / maximum(abs, J0)
    @assert length(r0) == nres && er < 1e-12 && eJ < 1e-12 "mismatch with reduced.py: $er $eJ"
end
A = alg == "geo" ? LevenbergMarquardt() :
    alg == "nogeo" ? LevenbergMarquardt(; disable_geodesic = Val(true)) : error("unknown ALG $alg")
log = open(joinpath(outdir, "log_r$(alg)_s$(s)_p$(p)_$(tag).txt"), "a")
# log line: arm s p k success max_order_res max_D1 maxcoef nsteps wall_s cpu_s retcode nf njacs
function run(k; record = true, maxiters = 3000)
    prob = NonlinearLeastSquaresProblem(NonlinearFunction(f!; jac = j!, resid_prototype = zeros(nres)), copy(Z[:, k+1]))
    t0 = time(); c0t = cputime()
    sol = solve(prob, A; maxiters, abstol = 1e-15, reltol = 1e-15)
    dt = time() - t0; dc = cputime() - c0t
    r = f!(zeros(nres), sol.u, nothing); ro = maximum(abs, r[1:nt]); rd = maximum(abs, r[nt+1:nt+s])
    x = tox(sol.u); succ = Int(ro < 1e-10 && rd < 1e-10)
    record || return
    println(log, "r$alg $s $p $k $succ $(round(ro, sigdigits=4)) $(round(rd, sigdigits=4)) $(round(maximum(abs, x), sigdigits=3)) $(sol.stats.nsteps) $(round(dt, digits=2)) $(round(dc, digits=2)) $(sol.retcode) $(sol.stats.nf) $(sol.stats.njacs)")
    flush(log)
    if succ == 1
        open(joinpath(outdir, "rsol_$(alg)_s$(s)_p$(p)_k$(k).txt"), "w") do io; foreach(v -> println(io, repr(v)), x); end
    end
end
run(0; record = false, maxiters = 5)   # compilation warm-up
println(stdout, "ready"); flush(stdout)
while true
    line = readline(stdin)
    (line == "quit" || isempty(line)) && break
    k = parse(Int, strip(line))
    run(k)
    println(stdout, "done $k"); flush(stdout)
end
close(log)
