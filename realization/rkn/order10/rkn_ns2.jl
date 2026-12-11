# Structured random-start search for explicit RKN methods (y'' = f(t, y)) with NonlinearSolve.jl
# LevenbergMarquardt (geodesic acceleration, the project's default), in a reduced parametrization x = x(z).
# Jacobian: analytic forward mode in the full variables plus the chain rule (checked against ForwardDiff at start).
#
# Usage: julia rkn_ns2.jl progfile p s nstarts timelimit seed tag outdir mode
#   progfile: from ../rkn_prog.py (all SN-trees of order <= p, "full") or rkn_prog_exact.py (exact right-hand sides,
#   needed by refine_z.jl).
#   mode: comma-separated tokens (or "none"):
#     B     bbar = b(1-c): b := d .* (1 .- c); the b-conditions are dropped (implied, HNW Lemma 14.13).
#     S0    c_1 = 0 and A1 = c^2/2 (a_i1 eliminated); conditions of trees with a kid (0,()) dropped (implied).
#     S1    (Ac)_i = c_i^3/6, (Ac^2)_i = c_i^4/12 for i >= 3 (a_i2, a_i3 eliminated; row 3 forces c_3 = 2 c_2,
#           Hairer 1982 (2.8)-(2.10), (2.17)); needs S0.  No conditions are dropped for S1.
#     E     c_s = 1.
#     D     soft: dA = d(1-c)^2/2 (s residuals); conditions of trees (0, (sigma,)) dropped (implied by D and the rest).
#     Z2    d_2 = 0 (Hairer 1982 (2.2)).
#     Ri_j  c_i = c_j (hard; c_j := c_i). Several allowed.
#     Ui_j  a_ij = 0 (hard).
#     Ci=v  c_i = v (hard, v a decimal number).   Ai_j=v  a_ij = v (hard; use j >= 4 with S1).
#   A success (all conditions of the FULL system, gamma-scaled, max < 1e-11) is written in the raw layout of
#   ../rkn_ns.jl (A strictly lower row by row, c, d, b), so refine_bf.jl and ../refine_rkn.py read it; results with
#   1e-11 <= max < 1e-8 are written as cand_*.txt.  Before the test, the LM result is polished by Gauss-Newton
#   steps (polish below).  Neither is a method until refine_z.jl converges (see NOTES.md).
using LinearAlgebra; BLAS.set_num_threads(1)
using NonlinearSolve, Random, Printf, ForwardDiff

const progfile = ARGS[1]; const p = parse(Int, ARGS[2]); const s = parse(Int, ARGS[3])
const nstarts = parse(Int, ARGS[4]); const tlim = parse(Float64, ARGS[5]); const seed = parse(Int, ARGS[6])
const tag = ARGS[7]; const outdir = ARGS[8]; const mode = ARGS[9]
const toks = Set(split(mode, ','))
has(t) = t in toks
const lines = readlines(progfile)
const nt = parse(Int, split(lines[1])[1])
# right-hand sides: exact if the program file has fractions (rkn_prog_exact.py), else floats (../rkn_prog.py)
prat(str) = occursin('/', str) ? (a = split(str, '/'); parse(BigInt, a[1]) // parse(BigInt, a[2])) : rationalize(BigInt, parse(Float64, str))
const K = Int[]; const KIDS = Vector{Vector{Int}}(); const DRq = Rational{BigInt}[]; const BF = Bool[]; const BRq = Rational{BigInt}[]
for l in lines[2:end]
    f = split(l); k = parse(Int, f[1]); m = parse(Int, f[2])
    push!(K, k); push!(KIDS, parse.(Int, f[3:2+m])); push!(DRq, prat(f[4+m])); push!(BF, f[5+m] == "1"); push!(BRq, prat(f[6+m]))
end
const DR = Float64.(DRq); const BR = Float64.(BRq)
const EXACT = occursin('/', lines[2])
rhsval(q, fl, ::Type{T}) where T = T === Float64 ? fl : BigFloat(q)
@assert K[1] == 0 && isempty(KIDS[1])      # tree 1 = single fat vertex, Phi = 1
# which conditions are kept in the reduced system
const keepD = trues(nt); const keepB = copy(BF)
if has("B"); keepB .= false; end
if has("S0"); for t in 1:nt; if 1 in KIDS[t]; keepD[t] = false; keepB[t] = false; end; end; end
if has("D"); for t in 1:nt; if K[t] == 0 && length(KIDS[t]) == 1; keepD[t] = false; end; end; end
const R = [(parse(Int, m.captures[1]), parse(Int, m.captures[2])) for m in eachmatch(r"R(\d+)_(\d+)", mode)]
const U = [(parse(Int, m.captures[1]), parse(Int, m.captures[2])) for m in eachmatch(r"U(\d+)_(\d+)", mode)]
const CF = [(parse(Int, m.captures[1]), parse(Float64, m.captures[2])) for m in eachmatch(r"C(\d+)=([-+0-9.eE]+)", mode)]
const AF = [((parse(Int, m.captures[1]), parse(Int, m.captures[2])), parse(Float64, m.captures[3])) for m in eachmatch(r"A(\d+)_(\d+)=([-+0-9.eE]+)", mode)]
const AFset = Set(first.(AF))
has("S1") && @assert has("S0")

# free parameters
const freeA = Tuple{Int,Int}[]
for i in 1:s, j in 1:i-1
    (has("S0") && j == 1) && continue
    (has("S1") && i >= 3 && (j == 2 || j == 3)) && continue
    (i, j) in U && continue
    (i, j) in AFset && continue
    push!(freeA, (i, j))
end
const fixedc = Set{Int}()
has("S0") && push!(fixedc, 1); has("S1") && push!(fixedc, 3); has("E") && push!(fixedc, s)
for (i, j) in R; push!(fixedc, j); end
for (i, v) in CF; push!(fixedc, i); end
const freec = [i for i in 1:s if !(i in fixedc)]
const freed = [i for i in 1:s if !(has("Z2") && i == 2)]
const freeb = has("B") ? Int[] : collect(1:s)
const NZ = length(freeA) + length(freec) + length(freed) + length(freeb)

function build(z::AbstractVector{T}) where T
    A = zeros(T, s, s); c = zeros(T, s); d = zeros(T, s); b = zeros(T, s)
    q = 0
    for (i, j) in freeA; q += 1; A[i, j] = z[q]; end
    for ((i, j), v) in AF; A[i, j] = T(v); end   # prescribed entries (calibration on square systems; j >= 4)
    for i in freec; q += 1; c[i] = z[q]; end
    for i in freed; q += 1; d[i] = z[q]; end
    for i in freeb; q += 1; b[i] = z[q]; end
    has("E") && (c[s] = one(T))
    has("S0") && (c[1] = zero(T))
    has("S1") && (c[3] = 2 * c[2])
    for (i, v) in CF; c[i] = T(v); end   # prescribed nodes (used for calibration on square systems)
    for (i, j) in R; c[j] = c[i]; end      # after c_1, c_3, c_s are set, so that e.g. R3_9 copies c_3 = 2 c_2
    if has("S1")
        A[3, 2] = 4 * c[2]^2 / 3
        for i in 4:s   # solve a_i2 c2 + a_i3 c3 = c_i^3/6 - rest, a_i2 c2^2 + a_i3 c3^2 = c_i^4/12 - rest
            r1 = c[i]^3 / 6 - sum(A[i, j] * c[j] for j in 4:i-1; init = zero(T))
            r2 = c[i]^4 / 12 - sum(A[i, j] * c[j]^2 for j in 4:i-1; init = zero(T))
            det = c[2] * c[3]^2 - c[3] * c[2]^2
            A[i, 2] = (r1 * c[3]^2 - r2 * c[3]) / det
            A[i, 3] = (c[2] * r2 - c[2]^2 * r1) / det
        end
    end
    if has("S0")
        c[1] = zero(T)
        for i in 2:s; A[i, 1] = c[i]^2 / 2 - sum(A[i, j] for j in 2:i-1; init = zero(T)); end
    end
    has("B") && (b .= d .* (1 .- c))
    A, c, d, b
end

function resid(A::AbstractMatrix{T}, c, d, b, reduced::Bool) where T
    V = Vector{Vector{T}}(undef, nt); r = T[]
    for t in 1:nt
        v = K[t] == 0 ? ones(T, s) : c .^ K[t]
        for u in KIDS[t]; v = v .* (A * V[u]); end
        V[t] = v
        if !reduced || keepD[t]; rh = rhsval(DRq[t], DR[t], T); push!(r, (dot(d, v) - rh) / rh); end
        if BF[t] && (!reduced || keepB[t]); rh = rhsval(BRq[t], BR[t], T); push!(r, (dot(b, v) - rh) / rh); end
    end
    if reduced && has("D")
        append!(r, A' * d .- d .* (1 .- c) .^ 2 ./ 2)
    end
    r
end
fz(z) = resid(build(z)..., true)
const nres = length(fz(zeros(NZ) .+ 0.3))
const nfull = length(resid(build(zeros(NZ) .+ 0.3)..., false))
const cfg = ForwardDiff.JacobianConfig(fz, zeros(NZ))
res!(r, z, _) = (r .= fz(z); r)
jac_fd!(J, z, _) = ForwardDiff.jacobian!(J, fz, z, cfg)

# Fast Jacobian: analytic forward mode in the full variables x = (A strictly lower, c, d, b) (P directions, the
# derivative of A*v with respect to a_ij is the unit term v_j e_i), then the chain rule J_z = J_x * dx/dz, with dx/dz
# from ForwardDiff of build (cheap).  The soft rows (D) are differentiated by ForwardDiff directly.
const NA = s * (s - 1) ÷ 2; const P = NA + 3s
const Aidx = zeros(Int, s, s); let q = 0; for i in 1:s, j in 1:i-1; q += 1; Aidx[i, j] = q; end; end
xvec(Acdb) = (A = Acdb[1]; vcat([A[i, j] for i in 1:s for j in 1:i-1], Acdb[2], Acdb[3], Acdb[4]))
xz(z) = xvec(build(z))
const cfgx = ForwardDiff.JacobianConfig(xz, zeros(NZ))
function softD(z)
    A, c, d, b = build(z)
    A' * d .- d .* (1 .- c) .^ 2 ./ 2
end
const Vb = zeros(s, nt); const DVb = [zeros(s, P) for _ in 1:nt]
const Aub = zeros(s); const DAub = zeros(s, P); const Jx = zeros(nres, P); const Gb = zeros(P, NZ)
function jac!(J, z, _)
    ForwardDiff.jacobian!(Gb, xz, z, cfgx)
    A, c, d, b = build(z)
    fill!(Jx, 0.0); m = 0
    for t in 1:nt
        k = K[t]; Dv = DVb[t]; fill!(Dv, 0.0)
        @inbounds for i in 1:s
            Vb[i, t] = k == 0 ? 1.0 : c[i]^k
            k > 0 && (Dv[i, NA+i] = k * c[i]^(k-1))
        end
        for u in KIDS[t]
            mul!(Aub, A, view(Vb, :, u))
            mul!(DAub, A, DVb[u])
            @inbounds for i in 2:s, j in 1:i-1; DAub[i, Aidx[i, j]] += Vb[j, u]; end
            @inbounds for q in 1:P, i in 1:s
                Dv[i, q] = Aub[i] * Dv[i, q] + Vb[i, t] * DAub[i, q]
            end
            @inbounds for i in 1:s; Vb[i, t] *= Aub[i]; end
        end
        if keepD[t]
            m += 1
            @inbounds for q in 1:P
                acc = 0.0
                for i in 1:s; acc += d[i] * Dv[i, q]; end
                Jx[m, q] = acc / DR[t]
            end
            @inbounds for i in 1:s; Jx[m, NA+s+i] += Vb[i, t] / DR[t]; end
        end
        if BF[t] && keepB[t]
            m += 1
            @inbounds for q in 1:P
                acc = 0.0
                for i in 1:s; acc += b[i] * Dv[i, q]; end
                Jx[m, q] = acc / BR[t]
            end
            @inbounds for i in 1:s; Jx[m, NA+2s+i] += Vb[i, t] / BR[t]; end
        end
    end
    mul!(view(J, 1:m, :), view(Jx, 1:m, :), Gb)
    if has("D")
        J[m+1:m+s, :] .= ForwardDiff.jacobian(softD, z)
    end
    J
end
let z = randn(MersenneTwister(3), NZ) .* 0.5, J1 = zeros(nres, NZ), J2 = zeros(nres, NZ)
    jac!(J1, z, nothing); jac_fd!(J2, z, nothing)
    println("fast Jacobian vs ForwardDiff: max abs difference ", maximum(abs, J1 .- J2), " (max entry ", maximum(abs, J2), ")")
end
println("p=$p s=$s tag=$tag mode=$mode free unknowns=$NZ reduced residuals=$nres full conditions=$nfull"); flush(stdout)

# Gauss-Newton polish of the LM result (LM often stalls near 1e-12 at solutions that are singular in the full
# variables): up to 8 steps z -= J \ r (least squares, pivoted QR), each accepted only if the residual decreases.
function polish(z)
    r = fz(z); nr = norm(r)
    (!isfinite(nr) || nr > 1e-5) && return z
    J = zeros(nres, NZ)
    for it in 1:8
        jac!(J, z, nothing)
        zn = z - qr(J, ColumnNorm()) \ r
        rn = fz(zn); nrn = norm(rn)
        (isfinite(nrn) && nrn < nr) || break
        z, r, nr = zn, rn, nrn
        nr < 1e-15 && break
    end
    z
end

mkpath(outdir)
rng = MersenneTwister(seed)
alg = LevenbergMarquardt()
t0 = time(); nsucc = 0; nst = 0; best = Inf
for k in 0:nstarts-1
    global nsucc, nst, best
    time() - t0 > tlim && break
    z0 = randn(rng, NZ) .* 0.5
    q = length(freeA); for i in freec; q += 1; z0[q] = rand(rng); end
    prob = NonlinearLeastSquaresProblem(NonlinearFunction(res!; jac = jac!, resid_prototype = zeros(nres)), z0)
    sol = try
        solve(prob, alg; maxiters = 3000, abstol = 1e-14, reltol = 1e-14)
    catch e
        println("start $k error $e"); continue
    end
    nst += 1
    zs = polish(sol.u)
    A, c, d, b = build(zs)
    rf = resid(A, c, d, b, false); mx = all(isfinite, rf) ? maximum(abs, rf) : Inf; best = min(best, mx)
    xfull = vcat([A[i, j] for i in 1:s for j in 1:i-1], c, d, b)
    if 1e-11 <= mx < 1e-8
        @printf("NEAR start %d maxres %.2e max|x| %.3g c=%s\n", k, mx, maximum(abs, xfull), string(round.(c, digits = 6)))
        if mx < 1e-8   # candidate for high-precision refinement (refine_z.jl decides)
            open(joinpath(outdir, "cand_s$(s)_p$(p)_$(tag)_$(seed)_$(k).txt"), "w") do f
                @printf(f, "# raw double candidate p=%d s=%d %s seed=%d start=%d res=%.3e mode=%s\n", p, s, tag, seed, k, norm(rf), mode)
                println(f, join([repr(v) for v in xfull], " "))
            end
        end
    end
    if mx < 1e-11
        nsucc += 1
        @printf("SUCCESS start %d maxres %.2e max|x| %.3g c=%s\n", k, mx, maximum(abs, xfull), string(round.(c, digits = 6)))
        open(joinpath(outdir, "raw_s$(s)_p$(p)_$(tag)_$(seed)_$(k).txt"), "w") do f
            @printf(f, "# raw double solution p=%d s=%d %s seed=%d start=%d res=%.3e mode=%s\n", p, s, tag, seed, k, norm(rf), mode)
            println(f, join([repr(v) for v in xfull], " "))
        end
    end
    if k < 3 || k % 200 == 0
        @printf("  stats start %d: %s\n", k, string(sol.stats))
    end
    if k % 200 == 0
        @printf("start %d t=%.0fs succ=%d last maxres=%.2e best=%.2e\n", k, time() - t0, nsucc, mx, best)
    end
    flush(stdout)
end
@printf("DONE starts=%d successes=%d time=%.0fs best maxres=%.2e\n", nst, nsucc, time() - t0, best)
