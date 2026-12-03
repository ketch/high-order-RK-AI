# NonlinearSolve LM (geodesic ON/OFF) in the reduced (Khashin) parametrization of search/reduced.py:
# b_2 = 0, C(2) at stages >= 3, Khashin's level-3 formula for a_k3, c_2 = 1 fixed; residuals
# [order conditions of x(z) (weighted); D(1); max(0, |x| - 50)], as in reduced.make_reduced_residual
# (mu = wD = 1, bound = 50). Jacobian: triangular kernel J_x(x(z)) * dx/dz (ForwardDiff) for the order
# rows, ForwardDiff for the D(1) and bound rows.
# FOLLOW-UP VERSION (ns_reduced_followup.jl): same model and solver as ns_reduced_driver.jl, but the
# coefficient bound is an argument and each start runs in chunks of CHUNK iterations (each chunk is a
# new solve() from the previous chunk's end point, so LM's damping state restarts every chunk), logging
# residuals and max|coef| after each chunk, to see whether near-misses settle at finite coefficients or
# keep growing.
# Usage: julia -t 1 --project=ENV ns_reduced_followup.jl s p BOUND CHUNK NCHUNKS outdir k1 [k2 ...]
# Log line: fu s p bound k chunk total_iters max_order_res max_D1 maxcoef seconds retcode
using LinearAlgebra; BLAS.set_num_threads(1)
using NonlinearSolve, ForwardDiff
include(joinpath(@__DIR__, "rkeval.jl")); include(joinpath(@__DIR__, "trijac_kernel.jl"))
s, p = parse.(Int, ARGS[1:2]); const BOUND = parse(Float64, ARGS[3]); CHUNK, NCHUNKS = parse.(Int, ARGS[4:5])
outdir = ARGS[6]; ks = parse.(Int, ARGS[7:end]); mkpath(outdir); const C2 = 1.0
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
    q = nt + s; er = maximum(abs, r[1:q] .- r0[1:q]) / (1 + maximum(abs, r0)); eJ = maximum(abs, J[1:q, :] .- J0[1:q, :]) / maximum(abs, J0)
    @assert length(r0) == nres && er < 1e-12 && eJ < 1e-12 "mismatch with reduced.py: $er $eJ"
end
A = LevenbergMarquardt()
log = open(joinpath(outdir, "log_fu_s$(s)_p$(p)_bound$(Int(BOUND)).txt"), "a")
function follow(k)
    u = copy(Z[:, k+1]); total = 0; t0 = time()
    for ch in 1:NCHUNKS
        prob = NonlinearLeastSquaresProblem(NonlinearFunction(f!; jac = j!, resid_prototype = zeros(nres)), u)
        sol = solve(prob, A; maxiters = CHUNK, abstol = 1e-15, reltol = 1e-15)
        u = sol.u; total += sol.stats.nsteps
        r = f!(zeros(nres), u, nothing); ro = maximum(abs, r[1:nt]); rd = maximum(abs, r[nt+1:nt+s])
        x = tox(u)
        println(log, "fu $s $p $(Int(BOUND)) $k $ch $total $(round(ro, sigdigits=4)) $(round(rd, sigdigits=4)) $(round(maximum(abs, x), sigdigits=4)) $(round(time() - t0, digits=1)) $(sol.retcode)")
        flush(log)
        if ro < 1e-10 && rd < 1e-10
            open(joinpath(outdir, "fusol_s$(s)_p$(p)_bound$(Int(BOUND))_k$(k).txt"), "w") do io; foreach(v -> println(io, repr(v)), x); end
            break
        end
        sol.retcode == ReturnCode.MaxIters || break
    end
    # save the final point z (reduced coordinates) for inspection
    open(joinpath(outdir, "fuend_s$(s)_p$(p)_bound$(Int(BOUND))_k$(k).txt"), "w") do io; foreach(v -> println(io, repr(v)), u); end
end
for k in ks; follow(k); end
close(log)
